# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import importlib.util
import os
import struct
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from mhctools._tflite_numpy import NumpyTFLiteInterpreter
from mhctools.artifacts import resolve_artifact_path
from mhctools import Panel, TCR, annotate_table
from mhctools.nettcr import (
    NetTCR,
    _BLOSUM50,
    _encode_feature,
    _load_interpreter,
)
from mhctools.pred import COLUMNS, Kind


# ---------------------------------------------------------------------------
# Minimal FlatBuffer builder for synthetic TFLite v3 unit tests (stdlib only).
# ---------------------------------------------------------------------------

class _FBBuilder:
    """Minimal FlatBuffer serializer for constructing synthetic TFLite tests."""

    def __init__(self, ident=b"TFL3"):
        self.buf = bytearray(b"\x00\x00\x00\x00" + ident)

    def _align(self, n):
        rem = len(self.buf) % n
        if rem:
            self.buf.extend(b"\x00" * (n - rem))

    def add_bytes_vec(self, data: bytes) -> int:
        self._align(4)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(data)))
        self.buf.extend(data)
        self._align(4)
        return pos

    def add_string(self, text: str) -> int:
        raw = text.encode("utf-8")
        self._align(4)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(raw)))
        self.buf.extend(raw + b"\x00")
        self._align(4)
        return pos

    def add_int32_vec(self, vals) -> int:
        self._align(4)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(vals)))
        for v in vals:
            self.buf.extend(struct.pack("<i", int(v)))
        return pos

    def add_float32_vec(self, vals) -> int:
        self._align(4)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(vals)))
        for v in vals:
            self.buf.extend(struct.pack("<f", float(v)))
        return pos

    def add_int64_vec(self, vals) -> int:
        self._align(8)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(vals)))
        for v in vals:
            self.buf.extend(struct.pack("<q", int(v)))
        return pos

    def add_table_vec(self, targets) -> int:
        self._align(4)
        pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(targets)))
        for target in targets:
            slot = len(self.buf)
            # FlatBuffer uoffset is unsigned forward offset; targets built
            # earlier are handled by placing the vector before tables, OR we
            # build tables AFTER reserving slots. Instead, pass None placeholders
            # via reserve_table_vec? Simpler: build table_vec by patching!
            assert target >= slot
            self.buf.extend(struct.pack("<I", target - slot))
        return pos

    def add_table(self, fields: dict[int, tuple[str, object]]) -> int:
        # FlatBuffers uoffsets are unsigned forward offsets (target >= slot).
        # Because tables reference child objects (strings, vectors, sub-tables),
        # we place the vtable + table body FIRST with placeholder uoffsets,
        # then write any deferred child payloads AFTER the table and patch!
        max_voff = max(fields.keys(), default=2)
        vtable_len = max_voff + 2
        self._align(2)
        vtable_pos = len(self.buf)
        self.buf.extend(b"\x00" * vtable_len)
        self._align(4)
        table_pos = len(self.buf)
        self.buf.extend(struct.pack("<i", table_pos - vtable_pos))

        fmt_map = {
            "i8": ("<b", 1),
            "u8": ("<B", 1),
            "bool": ("<B", 1),
            "i32": ("<i", 4),
            "u32": ("<I", 4),
            "u64": ("<Q", 8),
            "ref": ("<I", 4),
        }
        pending_refs = []
        for voff in sorted(fields.keys()):
            kind, val = fields[voff]
            fmt, align = fmt_map[kind]
            self._align(align)
            fpos = len(self.buf)
            struct.pack_into("<H", self.buf, vtable_pos + voff, fpos - table_pos)
            if kind == "ref":
                pending_refs.append((fpos, val))
                self.buf.extend(b"\x00\x00\x00\x00")
            else:
                self.buf.extend(struct.pack(fmt, int(val)))
        table_len = len(self.buf) - table_pos
        struct.pack_into("<HH", self.buf, vtable_pos, vtable_len, table_len)

        for slot_pos, builder_fn in pending_refs:
            target = builder_fn()
            assert target >= slot_pos
            struct.pack_into("<I", self.buf, slot_pos, target - slot_pos)
        return table_pos

    def add_table_list(self, builders) -> int:
        self._align(4)
        vec_pos = len(self.buf)
        self.buf.extend(struct.pack("<I", len(builders)))
        slots = []
        for _ in builders:
            slots.append(len(self.buf))
            self.buf.extend(b"\x00\x00\x00\x00")
        for slot_pos, fn in zip(slots, builders):
            target = fn()
            assert target >= slot_pos
            struct.pack_into("<I", self.buf, slot_pos, target - slot_pos)
        return vec_pos

    def finish(self, root_fn) -> bytes:
        root_pos = root_fn()
        struct.pack_into("<I", self.buf, 0, root_pos)
        return bytes(self.buf)


def _build_synthetic_tflite(
        *,
        version=3,
        ident=b"TFL3",
        opcodes=(),
        tensors=(),
        buffers=(b"",),
        sg_inputs=(),
        sg_outputs=(),
        operators=(),
        extra_subgraphs=0):
    """Build a valid TFLite v3 FlatBuffer binary from simple Python specs."""
    fb = _FBBuilder(ident=ident)

    def make_opcode(spec):
        fields = {}
        if "deprecated_code" in spec:
            fields[4] = ("i8", spec["deprecated_code"])
        if "custom_code" in spec:
            s = spec["custom_code"]
            fields[6] = ("ref", lambda s=s: fb.add_string(s))
        if "builtin_code" in spec:
            fields[10] = ("i32", spec["builtin_code"])
        return fb.add_table(fields)

    def make_buffer(raw: bytes):
        if raw:
            return fb.add_table({4: ("ref", lambda raw=raw: fb.add_bytes_vec(raw))})
        return fb.add_table({})

    def make_tensor(spec):
        fields = {
            6: ("i8", spec.get("type", 0)),
            8: ("u32", spec.get("buffer", 0)),
        }
        if "shape" in spec:
            sh = spec["shape"]
            fields[4] = ("ref", lambda sh=sh: fb.add_int32_vec(sh))
        if "name" in spec:
            nm = spec["name"]
            fields[10] = ("ref", lambda nm=nm: fb.add_string(nm))
        if "quantization" in spec:
            q = spec["quantization"]

            def make_quant(q=q):
                qf = {}
                if "scale" in q:
                    qf[8] = ("ref", lambda: fb.add_float32_vec(q["scale"]))
                if "zero_point" in q:
                    qf[10] = ("ref", lambda: fb.add_int64_vec(q["zero_point"]))
                return fb.add_table(qf)

            fields[12] = ("ref", make_quant)
        if spec.get("is_variable"):
            fields[14] = ("bool", True)
        if "shape_signature" in spec:
            ss = spec["shape_signature"]
            fields[18] = ("ref", lambda ss=ss: fb.add_int32_vec(ss))
        return fb.add_table(fields)

    def make_operator(spec):
        fields = {
            4: ("u32", spec["opcode_index"]),
            6: ("ref", lambda: fb.add_int32_vec(spec["inputs"])),
            8: ("ref", lambda: fb.add_int32_vec(spec["outputs"])),
        }
        if "options_type" in spec:
            fields[10] = ("u8", spec["options_type"])
        if "options_fields" in spec:
            of = spec["options_fields"]
            fields[12] = ("ref", lambda of=of: fb.add_table(of))
        return fb.add_table(fields)

    def make_subgraph():
        return fb.add_table({
            4: ("ref", lambda: fb.add_table_list([
                (lambda t=t: make_tensor(t)) for t in tensors
            ])),
            6: ("ref", lambda: fb.add_int32_vec(sg_inputs)),
            8: ("ref", lambda: fb.add_int32_vec(sg_outputs)),
            10: ("ref", lambda: fb.add_table_list([
                (lambda op=op: make_operator(op)) for op in operators
            ])),
        })

    def make_model():
        sg_builders = [make_subgraph] + [
            (lambda: fb.add_table({})) for _ in range(extra_subgraphs)
        ]
        return fb.add_table({
            4: ("u32", version),
            6: ("ref", lambda: fb.add_table_list([
                (lambda oc=oc: make_opcode(oc)) for oc in opcodes
            ])),
            8: ("ref", lambda: fb.add_table_list(sg_builders)),
            12: ("ref", lambda: fb.add_table_list([
                (lambda b=b: make_buffer(b)) for b in buffers
            ])),
        })

    return fb.finish(make_model)


# ---------------------------------------------------------------------------
# Pure-NumPy TFLite evaluator unit tests (offline, no models or TF required).
# ---------------------------------------------------------------------------

def test_tflite_numpy_conv2d_same_valid_stride_dilation_and_activations():
    # Build a synthetic CONV_2D graph and compare against explicit reference.
    rng = np.random.default_rng(7)
    x = rng.normal(size=(2, 4, 5, 3)).astype(np.float32)
    w = rng.normal(size=(4, 2, 3, 3)).astype(np.float32)
    b = rng.normal(size=(4,)).astype(np.float32)

    for padding, stride_h, stride_w, dil_h, dil_w, act in [
        (0, 1, 1, 1, 1, 1),  # SAME, stride 1, RELU
        (1, 1, 2, 1, 1, 3),  # VALID, stride (1,2), RELU6
        (0, 1, 1, 2, 1, 2),  # SAME, dilation (2,1), RELU_N1_TO_1
        (1, 1, 1, 1, 1, 4),  # VALID, TANH
    ]:
        model_bytes = _build_synthetic_tflite(
            opcodes=[{"builtin_code": 3}],  # CONV_2D
            buffers=[b"", w.tobytes(), b.tobytes()],
            tensors=[
                {"name": "x", "shape": [1, 4, 5, 3], "shape_signature": [-1, 4, 5, 3], "type": 0, "buffer": 0},
                {"name": "w", "shape": list(w.shape), "type": 0, "buffer": 1},
                {"name": "b", "shape": list(b.shape), "type": 0, "buffer": 2},
                {"name": "y", "shape": [1, 4, 5, 4], "type": 0, "buffer": 0},
            ],
            sg_inputs=[0],
            sg_outputs=[3],
            operators=[{
                "opcode_index": 0,
                "inputs": [0, 1, 2],
                "outputs": [3],
                "options_type": 1,  # Conv2DOptions
                "options_fields": {
                    4: ("i8", padding),
                    6: ("i32", stride_w),
                    8: ("i32", stride_h),
                    10: ("i8", act),
                    12: ("i32", dil_w),
                    14: ("i32", dil_h),
                },
            }],
        )
        interp = NumpyTFLiteInterpreter(model_content=model_bytes)
        got = interp.run({0: x})[3]

        # Naive loop reference
        n, h_in, w_in, _ = x.shape
        c_out, kh, kw, _ = w.shape
        eff_kh = (kh - 1) * dil_h + 1
        eff_kw = (kw - 1) * dil_w + 1
        if padding == 1:
            h_out = (h_in - eff_kh) // stride_h + 1
            w_out = (w_in - eff_kw) // stride_w + 1
            pt = pl = 0
        else:
            h_out = (h_in + stride_h - 1) // stride_h
            w_out = (w_in + stride_w - 1) // stride_w
            ph = max((h_out - 1) * stride_h + eff_kh - h_in, 0)
            pw = max((w_out - 1) * stride_w + eff_kw - w_in, 0)
            pt, pl = ph // 2, pw // 2
        ref = np.zeros((n, h_out, w_out, c_out), dtype=np.float32)
        for bi in range(n):
            for oh in range(h_out):
                for ow in range(w_out):
                    acc = b.copy()
                    for r in range(kh):
                        ih = oh * stride_h + r * dil_h - pt
                        if 0 <= ih < h_in:
                            for c in range(kw):
                                iw = ow * stride_w + c * dil_w - pl
                                if 0 <= iw < w_in:
                                    acc += np.einsum("oi,i->o", w[:, r, c, :], x[bi, ih, iw, :])
                    ref[bi, oh, ow, :] = acc
        if act == 1:
            ref = np.maximum(ref, 0.0)
        elif act == 2:
            ref = np.clip(ref, -1.0, 1.0)
        elif act == 3:
            ref = np.clip(ref, 0.0, 6.0)
        elif act == 4:
            ref = np.tanh(ref)
        np.testing.assert_allclose(got, ref, atol=1e-5)


def test_tflite_numpy_full_nettcr_op_chain_and_stateful_api():
    # Chain: EXPAND_DIMS -> RESHAPE (with -1) -> REDUCE_MAX -> CONCATENATION
    # -> FULLY_CONNECTED -> LOGISTIC
    rng = np.random.default_rng(42)
    x = rng.normal(size=(3, 5, 4)).astype(np.float32)
    axis_expand = np.array(-3, dtype=np.int32)
    reshape_shape = np.array([-1, 5, 4], dtype=np.int32)
    reduce_axis = np.array([1], dtype=np.int32)
    fc_w = rng.normal(size=(2, 8)).astype(np.float32)
    fc_b = np.array([0.25, -0.5], dtype=np.float32)

    model_bytes = _build_synthetic_tflite(
        opcodes=[
            {"builtin_code": 70},  # EXPAND_DIMS
            {"builtin_code": 22},  # RESHAPE
            {"builtin_code": 82},  # REDUCE_MAX
            {"builtin_code": 2},   # CONCATENATION
            {"builtin_code": 9},   # FULLY_CONNECTED
            {"builtin_code": 14},  # LOGISTIC
        ],
        buffers=[
            b"",
            axis_expand.tobytes(),
            reshape_shape.tobytes(),
            reduce_axis.tobytes(),
            fc_w.tobytes(),
            fc_b.tobytes(),
        ],
        tensors=[
            {"name": "in", "shape": [1, 5, 4], "shape_signature": [-1, 5, 4], "type": 0, "buffer": 0},
            {"name": "axis_exp", "shape": [], "type": 2, "buffer": 1},
            {"name": "rshape", "shape": [3], "type": 2, "buffer": 2},
            {"name": "raxes", "shape": [1], "type": 2, "buffer": 3},
            {"name": "fc_w", "shape": [2, 8], "type": 0, "buffer": 4},
            {"name": "fc_b", "shape": [2], "type": 0, "buffer": 5},
            {"name": "t_exp", "shape": [1, 1, 5, 4], "type": 0, "buffer": 0},
            {"name": "t_resh", "shape": [1, 5, 4], "type": 0, "buffer": 0},
            {"name": "t_max", "shape": [1, 4], "type": 0, "buffer": 0},
            {"name": "t_cat", "shape": [1, 8], "type": 0, "buffer": 0},
            {"name": "t_fc", "shape": [1, 2], "type": 0, "buffer": 0},
            {"name": "out", "shape": [1, 2], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[11],
        operators=[
            {"opcode_index": 0, "inputs": [0, 1], "outputs": [6], "options_type": 52, "options_fields": {}},
            {"opcode_index": 1, "inputs": [6, 2], "outputs": [7], "options_type": 0},
            {"opcode_index": 2, "inputs": [7, 3], "outputs": [8], "options_type": 27, "options_fields": {4: ("bool", False)}},
            {"opcode_index": 3, "inputs": [8, 8], "outputs": [9], "options_type": 10, "options_fields": {4: ("i32", 1), 6: ("i8", 0)}},
            {"opcode_index": 4, "inputs": [9, 4, 5], "outputs": [10], "options_type": 8, "options_fields": {4: ("i8", 0), 6: ("i8", 0), 8: ("bool", False), 10: ("bool", False)}},
            {"opcode_index": 5, "inputs": [10], "outputs": [11], "options_type": 0},
        ],
    )

    interp = NumpyTFLiteInterpreter(model_content=model_bytes)
    stateless = interp.run({0: x})[11]

    # Stateful TFLite API must produce identical results.
    interp.resize_tensor_input(0, [3, 5, 4])
    interp.allocate_tensors()
    interp.set_tensor(0, x)
    interp.invoke()
    stateful = interp.get_tensor(11)

    m = np.max(x, axis=1)
    cat = np.concatenate([m, m], axis=1)
    logits = cat @ fc_w.T + fc_b
    expected = (1.0 / (1.0 + np.exp(-logits))).astype(np.float32)

    np.testing.assert_allclose(stateless, expected, atol=1e-6)
    np.testing.assert_array_equal(stateless, stateful)


def test_tflite_numpy_logistic_extreme_values_no_overflow_warning():
    model_bytes = _build_synthetic_tflite(
        opcodes=[{"builtin_code": 14}],  # LOGISTIC
        tensors=[
            {"name": "x", "shape": [4], "shape_signature": [-1], "type": 0, "buffer": 0},
            {"name": "y", "shape": [4], "shape_signature": [-1], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[1],
        operators=[{"opcode_index": 0, "inputs": [0], "outputs": [1], "options_type": 0}],
    )
    interp = NumpyTFLiteInterpreter(model_content=model_bytes)
    x = np.array([-1000.0, -50.0, 0.0, 1000.0], dtype=np.float32)
    out = interp.run({0: x})[1]
    np.testing.assert_allclose(out, np.array([0.0, 0.0, 0.5, 1.0], dtype=np.float32), atol=1e-7)


def test_tflite_numpy_fails_closed_on_unsupported_op():
    model_bytes = _build_synthetic_tflite(
        opcodes=[{"builtin_code": 25}],  # SOFTMAX (not implemented)
        tensors=[
            {"name": "x", "shape": [1, 4], "type": 0, "buffer": 0},
            {"name": "y", "shape": [1, 4], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[1],
        operators=[{"opcode_index": 0, "inputs": [0], "outputs": [1], "options_type": 0}],
    )
    with pytest.raises(NotImplementedError, match="operator code 25"):
        NumpyTFLiteInterpreter(model_content=model_bytes)


def test_tflite_numpy_fails_closed_on_custom_op():
    model_bytes = _build_synthetic_tflite(
        opcodes=[{"builtin_code": 32, "custom_code": "MyCustomOp"}],
        tensors=[
            {"name": "x", "shape": [1, 4], "type": 0, "buffer": 0},
            {"name": "y", "shape": [1, 4], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[1],
        operators=[{"opcode_index": 0, "inputs": [0], "outputs": [1], "options_type": 0}],
    )
    with pytest.raises(NotImplementedError, match="MyCustomOp"):
        NumpyTFLiteInterpreter(model_content=model_bytes)


def test_tflite_numpy_fails_closed_on_quantized_tensor():
    model_bytes = _build_synthetic_tflite(
        opcodes=[{"builtin_code": 14}],
        tensors=[
            {"name": "q_in", "shape": [1, 4], "type": 0, "buffer": 0,
             "quantization": {"scale": [0.1], "zero_point": [0]}},
            {"name": "y", "shape": [1, 4], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[1],
        operators=[{"opcode_index": 0, "inputs": [0], "outputs": [1], "options_type": 0}],
    )
    with pytest.raises(NotImplementedError, match="Quantized"):
        NumpyTFLiteInterpreter(model_content=model_bytes)


def test_tflite_numpy_fails_closed_on_unsupported_dtype_version_and_header():
    with pytest.raises(ValueError, match="TFL3"):
        NumpyTFLiteInterpreter(model_content=b"\x00\x00\x00\x00NOPE")

    bad_ver = _build_synthetic_tflite(version=2)
    with pytest.raises(NotImplementedError, match="schema version 2"):
        NumpyTFLiteInterpreter(model_content=bad_ver)

    bad_dtype = _build_synthetic_tflite(
        tensors=[{"name": "q8", "shape": [1], "type": 9, "buffer": 0}],  # INT8
    )
    with pytest.raises(NotImplementedError, match="tensor type code 9"):
        NumpyTFLiteInterpreter(model_content=bad_dtype)

    multi_sg = _build_synthetic_tflite(extra_subgraphs=1)
    with pytest.raises(NotImplementedError, match="exactly 1 TFLite subgraph"):
        NumpyTFLiteInterpreter(model_content=multi_sg)


def test_load_interpreter_uses_pure_numpy_without_tensorflow(tmp_path):
    model_bytes = _build_synthetic_tflite(
        opcodes=[{"builtin_code": 14}],
        tensors=[
            {"name": "x", "shape": [1, 2], "type": 0, "buffer": 0},
            {"name": "y", "shape": [1, 2], "type": 0, "buffer": 0},
        ],
        sg_inputs=[0],
        sg_outputs=[1],
        operators=[{"opcode_index": 0, "inputs": [0], "outputs": [1], "options_type": 0}],
    )
    model_file = tmp_path / "tiny.tflite"
    model_file.write_bytes(model_bytes)
    interp = _load_interpreter(str(model_file))
    assert isinstance(interp, NumpyTFLiteInterpreter)
    assert "tensorflow" not in sys.modules
    assert "ai_edge_litert" not in sys.modules
    assert "tflite_runtime" not in sys.modules


# ---------------------------------------------------------------------------
# Encoding unit tests — no NetTCR install required.
# These pin the exact encoding reproduced from NetTCR-2.2 src/predict.py.
# ---------------------------------------------------------------------------


def test_encode_shape():
    arr = _encode_feature(["SIINFEKL"], "pep")
    assert arr.shape == (1, 12, 20)   # pep max length is 12
    assert arr.dtype == np.float32


def test_encode_residues_are_blosum_over_five():
    # First peptide residue 'S' -> BLOSUM50['S'] / 5
    arr = _encode_feature(["SIINFEKL"], "pep")
    np.testing.assert_allclose(arr[0, 0], _BLOSUM50["S"] / 5.0, rtol=1e-6)


def test_encode_padding_is_minus_one():
    # An 8-mer in a length-12 feature leaves positions 8..11 padded.
    arr = _encode_feature(["SIINFEKL"], "pep")
    assert np.all(arr[0, 8:] == -1.0)


def test_encode_is_case_insensitive():
    lower = _encode_feature(["siinfekl"], "pep")
    upper = _encode_feature(["SIINFEKL"], "pep")
    np.testing.assert_array_equal(lower, upper)


def test_encode_rejects_too_long():
    with pytest.raises(ValueError, match="max length"):
        _encode_feature(["A" * 13], "pep")   # pep max is 12


def test_encode_rejects_unknown_amino_acid():
    with pytest.raises(ValueError, match="Unknown amino acid"):
        _encode_feature(["SIINFEKB"], "pep")


def test_encode_batch():
    arr = _encode_feature(["SIINFEKL", "GILGFVFTL"], "pep")
    assert arr.shape == (2, 12, 20)


# ---------------------------------------------------------------------------
# Constructor error paths — no NetTCR install required.
# ---------------------------------------------------------------------------

def test_init_missing_path_raises():
    with pytest.raises(FileNotFoundError, match="incomplete"):
        NetTCR(nettcr_path="/nonexistent/nettcr")


def test_init_no_models_raises(tmp_path):
    # Directory exists but contains no *.tflite ensemble.
    with pytest.raises(FileNotFoundError, match="missing"):
        NetTCR(nettcr_path=str(tmp_path))


# ---------------------------------------------------------------------------
# Model tests — require a cloned NetTCR-2.2 (weights) and a TFLite runtime.
# ---------------------------------------------------------------------------

try:
    NETTCR_DIR = resolve_artifact_path("nettcr")
except FileNotFoundError:
    NETTCR_DIR = None
if NETTCR_DIR and not os.path.isdir(os.path.join(
        NETTCR_DIR, "models", "nettcr_2_2_pan", "checkpoint")):
    NETTCR_DIR = None

requires_nettcr = pytest.mark.skipif(
    NETTCR_DIR is None,
    reason="NetTCR-2.2 not installed (set NETTCR_DIR or clone to ~/NetTCR-2.2)")


class _FakeNetTCR(NetTCR):
    def __init__(self):
        self.calls = []

    def _predict_raw(self, peptides, tcrs):
        self.calls.append((
            list(peptides),
            [tcr.cdr_dict() for tcr in tcrs],
        ))
        return np.array(
            [0.25 + 0.1 * i for i in range(len(peptides))],
            dtype=np.float32)


def _nettcr_dataframe(column_names=None):
    values = {
        "peptide": ["SPRWYFYYL", "AVFDRKSDAK"],
        "cdr1a": ["KALYS", "VGISA"],
        "cdr2a": ["LLKGGEQ", "LSSGK"],
        "cdr3a": ["GTEIGGGTSYGKLT", "AVFNTGNQFY"],
        "cdr1b": ["MNHEY", "SGDLS"],
        "cdr2b": ["SMNVEV", "YYNGEE"],
        "cdr3b": ["ASGTETQY", "ASTPWGRGTDTQY"],
    }
    if column_names:
        values = {column_names.get(key, key): value
                  for key, value in values.items()}
    return pd.DataFrame(values)


def test_nettcr_annotation_scores_only_distinct_row_pairs():
    tcr1, tcr2 = [TCR.from_dict(row) for row in _nettcr_dataframe().to_dict("records")]
    table = pd.DataFrame({
        "peptide": ["SPRWYFYYL"] * 4,
        "tcr": [tcr1, tcr2, tcr1, None],
        "allele": ["A0201", "B0702", "B0702", "A0201"],
    })
    model = _FakeNetTCR()
    inputs = (["SPRWYFYYL"] * 2, [tcr1.cdr_dict(), tcr2.cdr_dict()])
    for frame in (Panel([model]).annotate(table, allele_column="allele"),
                  annotate_table(table, [model], allele_column="allele")):
        score = frame["fakenettcr_score"]
        assert score.iloc[:3].tolist() == pytest.approx([0.25, 0.35, 0.25])
        assert pd.isna(score.iloc[3])
        assert frame["fakenettcr_score_best_allele"].isna().all()
    assert model.calls == [inputs, inputs]


def test_predict_accepts_one_shot_iterators():
    predictor = _FakeNetTCR()
    peptides = ["SPRWYFYYL", "AVFDRKSDAK"]
    tcrs = [
        TCR(cdr1a="KALYS", cdr2a="LLKGGEQ", cdr3a="GTEIGGGTSYGKLT",
            cdr1b="MNHEY", cdr2b="SMNVEV", cdr3b="ASGTETQY"),
        TCR(cdr1a="VGISA", cdr2a="LSSGK", cdr3a="AVFNTGNQFY",
            cdr1b="SGDLS", cdr2b="YYNGEE", cdr3b="ASTPWGRGTDTQY"),
    ]

    results = predictor.predict(iter(peptides), iter(tcrs))

    assert len(results) == 2
    assert [[p.peptide for p in r.preds] for r in results] == [
        ["SPRWYFYYL", "SPRWYFYYL"],
        ["AVFDRKSDAK", "AVFDRKSDAK"],
    ]
    assert [[p.tcr for p in r.preds] for r in results] == [
        ["GTEIGGGTSYGKLT/ASGTETQY", "AVFNTGNQFY/ASTPWGRGTDTQY"],
        ["GTEIGGGTSYGKLT/ASGTETQY", "AVFNTGNQFY/ASTPWGRGTDTQY"],
    ]

    df = predictor.predict_dataframe(iter(peptides), iter(tcrs), sample_name="s1")
    assert len(df) == 4
    assert df["peptide"].tolist() == [
        "SPRWYFYYL", "SPRWYFYYL", "AVFDRKSDAK", "AVFDRKSDAK",
    ]


def test_predict_dataframe_builds_tcrs_from_canonical_columns():
    predictor = _FakeNetTCR()
    df = _nettcr_dataframe()

    out = predictor.predict_dataframe(df, sample_name="sample1")

    assert predictor.calls == [(
        ["SPRWYFYYL", "AVFDRKSDAK"],
        [
            {
                "a1": "KALYS",
                "a2": "LLKGGEQ",
                "a3": "GTEIGGGTSYGKLT",
                "b1": "MNHEY",
                "b2": "SMNVEV",
                "b3": "ASGTETQY",
            },
            {
                "a1": "VGISA",
                "a2": "LSSGK",
                "a3": "AVFNTGNQFY",
                "b1": "SGDLS",
                "b2": "YYNGEE",
                "b3": "ASTPWGRGTDTQY",
            },
        ],
    )]
    assert list(out.columns) == list(COLUMNS)
    assert out["sample_name"].tolist() == ["sample1", "sample1"]
    assert out["peptide"].tolist() == ["SPRWYFYYL", "AVFDRKSDAK"]
    assert out["tcr"].tolist() == [
        "GTEIGGGTSYGKLT/ASGTETQY",
        "AVFNTGNQFY/ASTPWGRGTDTQY",
    ]
    assert out["score"].tolist() == pytest.approx([0.25, 0.35])


def test_predict_dataframe_accepts_custom_column_mapping():
    predictor = _FakeNetTCR()
    df = _nettcr_dataframe({
        "peptide": "epitope",
        "cdr1a": "A1",
        "cdr2a": "A2",
        "cdr3a": "A3",
        "cdr1b": "B1",
        "cdr2b": "B2",
        "cdr3b": "B3",
    })

    out = predictor.predict_dataframe(
        df,
        peptide_col="epitope",
        cdr_cols={
            "cdr1a": "A1",
            "cdr2a": "A2",
            "cdr3a": "A3",
            "cdr1b": "B1",
            "cdr2b": "B2",
            "cdr3b": "B3",
        })

    assert predictor.calls[0][0] == ["SPRWYFYYL", "AVFDRKSDAK"]
    assert predictor.calls[0][1][0]["a3"] == "GTEIGGGTSYGKLT"
    assert out["peptide"].tolist() == ["SPRWYFYYL", "AVFDRKSDAK"]


def test_panel_preserves_nettcr_paired_dataframe_and_validation():
    predictor = _FakeNetTCR()
    table = _nettcr_dataframe({"peptide": "epitope", "cdr3b": "beta"})
    options = dict(peptide_col="epitope", cdr_cols={"cdr3b": "beta"}, sample_name="s1")
    expected = predictor.predict_dataframe(table, **options)
    for panel in (Panel([predictor]), Panel([Panel([predictor])])):
        pd.testing.assert_frame_equal(
            panel.predict_dataframe(table, **options), expected, check_exact=True)
        with pytest.raises(ValueError, match="tcrs must be omitted"):
            panel.predict_dataframe(table, tcrs=TCR(), **options)
    with pytest.raises(TypeError, match="annotate"):
        Panel([predictor, _FakeNetTCR()]).predict_dataframe(table)


def test_predict_dataframe_preserves_existing_cross_product_api():
    predictor = _FakeNetTCR()
    tcr = TCR(cdr3a="CAVR", cdr3b="CASS")

    out = predictor.predict_dataframe(["SPRWYFYYL"], [tcr])

    assert predictor.calls == [(
        ["SPRWYFYYL"],
        [{
            "a1": "",
            "a2": "",
            "a3": "CAVR",
            "b1": "",
            "b2": "",
            "b3": "CASS",
        }],
    )]
    assert out["tcr"].tolist() == ["CAVR/CASS"]


def test_predict_dataframe_missing_column_raises():
    predictor = _FakeNetTCR()
    df = _nettcr_dataframe().drop(columns=["cdr2b"])

    with pytest.raises(ValueError, match="cdr2b"):
        predictor.predict_dataframe(df)


def test_predict_dataframe_unknown_cdr_mapping_key_raises():
    predictor = _FakeNetTCR()
    df = _nettcr_dataframe()

    with pytest.raises(ValueError, match="cdr4a"):
        predictor.predict_dataframe(df, cdr_cols={"cdr4a": "cdr4a"})


# Reference ensemble predictions produced by running NetTCR-2.2's OWN
# `src/predict.py` over all 20 pan-model checkpoints and averaging the
# outputs -- the canonical ensemble defined in `src/make_webserver_prediction.py`
# (`avg_prediction / 20`). These come from upstream code, not this wrapper, so
# the test is not circular. Inputs are real TCRs from NetTCR's own
# `data/nettcr_2_2_limited_dataset.csv`. Fields: (peptide, A1, A2, A3, B1, B2, B3).
PUBLISHED_ENSEMBLE = [
    (("SPRWYFYYL", "KALYS", "LLKGGEQ", "GTEIGGGTSYGKLT", "MNHEY", "SMNVEV", "ASGTETQY"), 0.060078),
    (("KSKRTPMGF", "DSAIYN", "IQSSQRE", "AVRNYGGATNKLI", "PRHDT", "FYEKMQ", "ASSLTTGGRNEQF"), 0.062686),
    (("AVFDRKSDAK", "VGISA", "LSSGK", "AVFNTGNQFY", "SGDLS", "YYNGEE", "ASTPWGRGTDTQY"), 0.566735),
    (("RPPIFIRRL", "TTLSN", "LVKSGEV", "AGADAGNNRKLI", "SGHRS", "YFSETQ", "ASSLDQGAYEQY"), 0.011056),
    (("KLGGALQAK", "DSAIYN", "IQSSQRE", "AVRPHSGGGADGLT", "SGHDY", "FNNNVP", "ASSPGDYGYT"), 0.410461),
    (("GILGFVFTL", "VSGLRG", "LYSAGEE", "AVPTILTGGGNKLT", "LNHNV", "YYDKDF", "ATSRVQETQY"), 0.024195),
]
# AVFDRKSDAK is the one true binder (binder=1) in this sample.
PUBLISHED_BINDER = "AVFDRKSDAK"


def _row_to_pair(row):
    peptide, a1, a2, a3, b1, b2, b3 = row
    return peptide, TCR(cdr1a=a1, cdr2a=a2, cdr3a=a3,
                        cdr1b=b1, cdr2b=b2, cdr3b=b3)


@pytest.fixture(scope="module")
def predictor():
    return NetTCR(nettcr_path=NETTCR_DIR)


@pytest.mark.requires_external_tool
@requires_nettcr
def test_init_lazy(predictor):
    assert predictor._interpreters is None
    assert len(predictor._model_paths) > 0
    assert "not loaded" in str(predictor)


@pytest.mark.requires_external_tool
@requires_nettcr
def test_reproduces_published_ensemble(predictor):
    """The wrapper must reproduce NetTCR's own 20-model ensemble output."""
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    results = predictor.predict_pairs(pairs)
    for (row, expected), pp in zip(PUBLISHED_ENSEMBLE, results):
        got = pp.preds[0].score
        assert got == pytest.approx(expected, abs=1e-3), (
            "%s: expected %.6f (upstream ensemble), got %.6f"
            % (row[0], expected, got))


@pytest.mark.requires_external_tool
@requires_nettcr
def test_published_binder_ranks_top(predictor):
    """The labeled binder should outscore every non-binder in the sample."""
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    scores = {row[0]: pp.preds[0].score
              for (row, _), pp in zip(PUBLISHED_ENSEMBLE,
                                      predictor.predict_pairs(pairs))}
    binder = scores[PUBLISHED_BINDER]
    others = [s for pep, s in scores.items() if pep != PUBLISHED_BINDER]
    assert binder > max(others)


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_pairs_kind_and_fields(predictor):
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    for (row, _), pp in zip(PUBLISHED_ENSEMBLE, predictor.predict_pairs(pairs)):
        pep, tcr = _row_to_pair(row)
        pred = pp.preds[0]
        assert pred.kind == Kind.pMHC_TCR_binding
        assert pred.peptide == pep
        assert pred.tcr == tcr.identifier
        assert pred.allele == ""
        assert pred.predictor_name == "nettcr"
        assert pred.value is None          # no native units for TCR binding
        assert 0.0 <= pred.score <= 1.0


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_cross_product(predictor):
    peptides = ["AVFDRKSDAK", "GILGFVFTL"]
    tcrs = [_row_to_pair(PUBLISHED_ENSEMBLE[2][0])[1],
            _row_to_pair(PUBLISHED_ENSEMBLE[5][0])[1]]
    results = predictor.predict(peptides, tcrs)
    assert Panel([Panel([predictor])]).predict(peptides, tcrs=tcrs) == results
    assert len(results) == len(peptides)
    for pp in results:
        assert len(pp.preds) == len(tcrs)
        assert pp.tcrs == {t.identifier for t in tcrs}


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_single_peptide_single_tcr(predictor):
    _, tcr = _row_to_pair(PUBLISHED_ENSEMBLE[2][0])
    results = predictor.predict("AVFDRKSDAK", tcr)
    assert len(results) == 1
    assert len(results[0].preds) == 1


@pytest.mark.requires_external_tool
@requires_nettcr
def test_batch_matches_single(predictor):
    """A batched call and per-pair calls must give identical scores
    (guards the allocation-caching path against batch-size bugs)."""
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    batched = [pp.preds[0].score for pp in predictor.predict_pairs(pairs)]
    singly = [predictor.predict_pairs([p])[0].preds[0].score for p in pairs]
    np.testing.assert_allclose(batched, singly, atol=1e-6)


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_models_stay_loaded(predictor):
    predictor.predict_pairs([_row_to_pair(PUBLISHED_ENSEMBLE[0][0])])
    assert predictor._interpreters is not None
    assert "loaded" in str(predictor)


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_repeated_calls_consistent(predictor):
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    r1 = predictor.predict_pairs(pairs)
    r2 = predictor.predict_pairs(pairs)
    for a, b in zip(r1, r2):
        assert a.preds[0].score == b.preds[0].score


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_empty_tcrs(predictor):
    results = predictor.predict(["GILGFVFTL"], [])
    assert len(results) == 1
    assert results[0].preds == ()


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_dataframe_schema(predictor):
    _, tcr = _row_to_pair(PUBLISHED_ENSEMBLE[2][0])
    df = predictor.predict_dataframe(["AVFDRKSDAK"], [tcr])
    assert list(df.columns) == list(COLUMNS)
    assert df["tcr"].iloc[0] == tcr.identifier
    assert df["kind"].iloc[0] == Kind.pMHC_TCR_binding


@pytest.mark.requires_external_tool
@requires_nettcr
def test_bad_tcr_type_raises(predictor):
    with pytest.raises(TypeError, match="TCR"):
        predictor.predict_pairs([("SIINFEKL", "not-a-tcr")])


@pytest.mark.requires_external_tool
@requires_nettcr
def test_predict_does_not_import_tensorflow_or_litert(predictor):
    predictor.predict_pairs([_row_to_pair(PUBLISHED_ENSEMBLE[0][0])])
    assert "tensorflow" not in sys.modules
    assert "ai_edge_litert" not in sys.modules
    assert "tflite_runtime" not in sys.modules


@pytest.mark.requires_external_tool
@requires_nettcr
def test_parity_with_tensorflow_tflite_when_installed(predictor):
    """When TensorFlow is present in the environment, verify all 20 pan models
    agree with tf.lite.Interpreter in a subprocess (keeping host TF-free)."""
    pairs = [_row_to_pair(row) for row, _ in PUBLISHED_ENSEMBLE]
    np_scores = [pp.preds[0].score for pp in predictor.predict_pairs(pairs)]
    assert "tensorflow" not in sys.modules
    if importlib.util.find_spec("tensorflow") is None:
        return

    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    script = (
        "import glob, json, os, sys, warnings\n"
        f"sys.path.insert(0, {repo_root!r})\n"
        "import numpy as np\n"
        "from mhctools._tflite_numpy import NumpyTFLiteInterpreter\n"
        "from mhctools.nettcr import _encode_feature\n"
        "from mhctools.tcr import TCR\n"
        "rows = json.loads(sys.argv[1])\n"
        "checkpoint_dir = sys.argv[2]\n"
        "peps = [r[0] for r in rows]\n"
        "tcrs = [TCR(cdr1a=r[1], cdr2a=r[2], cdr3a=r[3], cdr1b=r[4], cdr2b=r[5], cdr3b=r[6]) for r in rows]\n"
        "enc = {'pep': _encode_feature(peps, 'pep')}\n"
        "for k in ('a1', 'a2', 'a3', 'b1', 'b2', 'b3'):\n"
        "    enc[k] = _encode_feature([t.cdr_dict()[k] for t in tcrs], k)\n"
        "models = sorted(glob.glob(os.path.join(checkpoint_dir, '*.tflite')))\n"
        "assert len(models) == 20\n"
        "with warnings.catch_warnings():\n"
        "    warnings.simplefilter('ignore')\n"
        "    import tensorflow as tf\n"
        "    max_diff = 0.0\n"
        "    tf_total = np.zeros(len(rows), dtype=np.float64)\n"
        "    for p in models:\n"
        "        np_i = NumpyTFLiteInterpreter(model_path=p)\n"
        "        np_out = np_i.run({d['index']: enc[d['name'].split(':')[0].split('_')[-1]] for d in np_i.get_input_details()})[np_i.get_output_details()[0]['index']].reshape(-1)\n"
        "        tf_i = tf.lite.Interpreter(model_path=p)\n"
        "        for d in tf_i.get_input_details():\n"
        "            tf_i.resize_tensor_input(d['index'], [len(rows), d['shape'][1], d['shape'][2]])\n"
        "        out_d = tf_i.get_output_details()[0]\n"
        "        tf_i.resize_tensor_input(out_d['index'], [len(rows), out_d['shape'][1]])\n"
        "        tf_i.allocate_tensors()\n"
        "        for d in tf_i.get_input_details():\n"
        "            tf_i.set_tensor(d['index'], enc[d['name'].split(':')[0].split('_')[-1]])\n"
        "        tf_i.invoke()\n"
        "        tf_out = tf_i.get_tensor(out_d['index']).reshape(-1)\n"
        "        max_diff = max(max_diff, float(np.max(np.abs(np_out - tf_out))))\n"
        "        tf_total += tf_out\n"
        "    print(json.dumps({'max_diff': max_diff, 'ensemble': (tf_total / len(models)).tolist()}))\n"
    )
    import json
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR", "/tmp/mpl-cache")
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            script,
            json.dumps([list(row) for row, _ in PUBLISHED_ENSEMBLE]),
            predictor.checkpoint_dir,
        ],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    )
    payload = json.loads(proc.stdout.strip().splitlines()[-1])
    assert payload["max_diff"] < 1e-5
    np.testing.assert_allclose(np_scores, payload["ensemble"], atol=1e-5)
    assert "tensorflow" not in sys.modules
