# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for the DeepImmuno class-I immunogenicity wrapper.

Parser, checkpoint-reader, pure-NumPy model, and validation tests are
binary-free. The end-to-end tests run natively in-process whenever a DeepImmuno
checkout is available (``mhctools fetch deepimmuno`` or ``DEEPIMMUNO_HOME``) —
no TensorFlow or Keras-2 environment is required. When ``DEEPIMMUNO_PYTHON`` is
also provisioned, an additional cross-check compares native NumPy output
against upstream ``deepimmuno-cnn.py``.
"""

from functools import lru_cache
import os
import struct
import subprocess
import sys
from tempfile import NamedTemporaryFile

import numpy as np
import pytest

from mhctools import DeepImmuno, Kind, UnsupportedResidueError
from mhctools._tf_checkpoint import (
    _LEVELDB_TABLE_MAGIC,
    _snappy_decompress,
    load_tf_checkpoint,
)
from mhctools.artifacts import resolve_artifact_path
from mhctools.deepimmuno import (
    _REQUIRED_TENSOR_SHAPES,
    _DeepImmunoNativeModel,
    _deepimmuno_allele,
    deepimmuno_runtime_available,
    parse_deepimmuno_results,
)
from tests.snapshot_fixtures import populate_snapshot


# Captured DeepImmuno (multiple-mode) output — tab separated.
_OUTPUT = (
    "peptide\tHLA\timmunogenicity\n"
    "NLVPMVATV\tHLA-A*0201\t0.95676666\n"
    "GILGFVFTL\tHLA-A*0201\t0.8871707\n")


def _write(text):
    f = NamedTemporaryFile("w", suffix="_deepimmuno.txt", delete=False)
    f.write(text)
    f.close()
    return f.name


def _encode_varint(value: int) -> bytes:
    out = bytearray()
    while True:
        chunk = value & 0x7F
        value >>= 7
        if value:
            out.append(chunk | 0x80)
        else:
            out.append(chunk)
            return bytes(out)


def _write_synthetic_tf_checkpoint(prefix, tensors: dict[str, np.ndarray]):
    """Write a minimal uncompressed TensorFlow v2 checkpoint for unit testing."""
    data_buf = bytearray()
    entries: list[tuple[bytes, bytes]] = []

    # Empty key -> BundleHeaderProto { num_shards = 1 }
    header = bytes([0x08, 0x01])
    entries.append((b"", header))

    for name in sorted(tensors):
        arr = np.ascontiguousarray(tensors[name], dtype="<f4")
        offset = len(data_buf)
        raw = arr.tobytes()
        data_buf.extend(raw)

        # TensorShapeProto: repeated Dim dim = 2; message Dim { int64 size = 1; }
        shape_proto = bytearray()
        for dim in arr.shape:
            dim_proto = bytes([0x08]) + _encode_varint(dim)
            shape_proto.extend(bytes([0x12]) + _encode_varint(len(dim_proto)) + dim_proto)

        # BundleEntryProto: dtype=1 (DT_FLOAT=1), shape=2, shard_id=3 (0), offset=4, size=5
        entry = bytearray()
        entry.extend(bytes([0x08, 0x01]))
        entry.extend(bytes([0x12]) + _encode_varint(len(shape_proto)) + shape_proto)
        entry.extend(bytes([0x20]) + _encode_varint(offset))
        entry.extend(bytes([0x28]) + _encode_varint(len(raw)))
        entries.append((name.encode("utf-8"), bytes(entry)))

    def _build_block(kv_pairs):
        buf = bytearray()
        for k, v in kv_pairs:
            buf.extend(_encode_varint(0))
            buf.extend(_encode_varint(len(k)))
            buf.extend(_encode_varint(len(v)))
            buf.extend(k)
            buf.extend(v)
        buf.extend(struct.pack("<II", 0, 1))  # 1 restart at offset 0
        return bytes(buf)

    data_block = _build_block(entries)
    data_handle = _encode_varint(0) + _encode_varint(len(data_block))
    index_block = _build_block([(entries[-1][0], data_handle)])
    meta_block = _build_block([])

    file_buf = bytearray()
    file_buf.extend(data_block)
    file_buf.extend(b"\x00\x00\x00\x00\x00")  # compression=0 + dummy crc32

    meta_off = len(file_buf)
    file_buf.extend(meta_block)
    file_buf.extend(b"\x00\x00\x00\x00\x00")

    idx_off = len(file_buf)
    file_buf.extend(index_block)
    file_buf.extend(b"\x00\x00\x00\x00\x00")

    footer = bytearray()
    footer.extend(_encode_varint(meta_off) + _encode_varint(len(meta_block)))
    footer.extend(_encode_varint(idx_off) + _encode_varint(len(index_block)))
    footer.extend(b"\x00" * (40 - len(footer)))
    footer.extend(struct.pack("<Q", _LEVELDB_TABLE_MAGIC))
    file_buf.extend(footer)

    prefix_str = str(prefix)
    with open(prefix_str + ".index", "wb") as f:
        f.write(file_buf)
    with open(prefix_str + ".data-00000-of-00001", "wb") as f:
        f.write(data_buf)


# --- parser / helpers (binary-free) -----------------------------------------

def test_parse_deepimmuno_results_ordered_scores():
    path = _write(_OUTPUT)
    try:
        scores = parse_deepimmuno_results(path)
    finally:
        os.remove(path)
    assert scores == pytest.approx([0.95676666, 0.8871707])


def test_parse_deepimmuno_rejects_missing_column():
    path = _write("peptide\tHLA\nNLVPMVATV\tHLA-A*0201\n")
    try:
        with pytest.raises(ValueError, match="immunogenicity"):
            parse_deepimmuno_results(path)
    finally:
        os.remove(path)


def test_deepimmuno_allele_format():
    # mhctools canonical HLA-A*02:01 -> DeepImmuno's colon-free HLA-A*0201.
    assert _deepimmuno_allele("HLA-A*02:01") == "HLA-A*0201"
    assert _deepimmuno_allele("A0201") == "HLA-A*0201"
    assert _deepimmuno_allele("HLA-B*35:01") == "HLA-B*3501"


# --- pure-Python checkpoint reader & native model (binary-free) -------------

def test_snappy_decompress_literals_and_overlapping_copies():
    # Uncompressed "ABCDABCDABCD" (12 bytes): 4-byte literal "ABCD" + 8-byte copy offset=4.
    compressed = bytes([
        12,              # uncompressed length
        (3 << 2) | 0,    # literal len 4
        65, 66, 67, 68,  # "ABCD"
        (4 << 2) | 1,    # copy kind 1, len = 4 + 4 = 8
        4,               # offset = 4 (overlapping repeat)
    ])
    assert _snappy_decompress(compressed) == b"ABCDABCDABCD"


def test_load_tf_checkpoint_roundtrip_and_filtering(tmp_path):
    ckpt = tmp_path / "ckpt"
    expected = {
        "layer_with_weights-0/bias/.ATTRIBUTES/VARIABLE_VALUE": np.arange(4, dtype=np.float32),
        "layer_with_weights-0/kernel/.ATTRIBUTES/VARIABLE_VALUE": np.linspace(
            -1.0, 1.0, 6, dtype=np.float32).reshape(2, 3),
    }
    _write_synthetic_tf_checkpoint(ckpt, expected)

    loaded = load_tf_checkpoint(ckpt)
    assert set(loaded) == set(expected)
    for key, arr in expected.items():
        np.testing.assert_array_equal(loaded[key], arr)

    subset = load_tf_checkpoint(
        ckpt, keys=["layer_with_weights-0/bias/.ATTRIBUTES/VARIABLE_VALUE"])
    assert list(subset) == ["layer_with_weights-0/bias/.ATTRIBUTES/VARIABLE_VALUE"]

    # Bad magic raises ValueError.
    (tmp_path / "bad.index").write_bytes(b"\x00" * 64)
    with pytest.raises(ValueError, match="magic"):
        load_tf_checkpoint(tmp_path / "bad")


def test_native_model_end_to_end_on_synthetic_checkpoint(tmp_path):
    home = tmp_path / "deepimmuno"
    home.mkdir()
    populate_snapshot(home, "deepimmuno")

    rng = np.random.default_rng(7)
    pca = rng.normal(size=(21, 12)).astype(np.float32)
    np.savetxt(home / "data" / "after_pca.txt", pca)
    (home / "data" / "hla2paratopeTable_aligned.txt").write_text(
        "HLA\tpseudo\n"
        "HLA-A*0201\t" + ("A" * 46) + "\n"
        "HLA-C*1202\t" + ("C" * 46) + "\n"
    )
    ckpt_dir = home / "models" / "cnn_model_331_3_7"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    weights = {
        key: (
            np.ones(shape, dtype=np.float32)
            if key.endswith(("gamma/.ATTRIBUTES/VARIABLE_VALUE", "moving_variance/.ATTRIBUTES/VARIABLE_VALUE"))
            else rng.normal(scale=0.1, size=shape).astype(np.float32)
        )
        for key, shape in _REQUIRED_TENSOR_SHAPES.items()
    }
    _write_synthetic_tf_checkpoint(str(ckpt_dir) + "/", weights)

    # Known allele + rescued allele (HLA-C*12:03 -> HLA-C*1202), 9-mer + 10-mer + X residue.
    predictor = DeepImmuno(
        alleles=["HLA-A*02:01", "HLA-C*12:03"], deepimmuno_home=str(home))
    results = predictor.predict(["GILGFVFTL", "ELAGIGILTV", "GILXFVFTL"])
    assert len(results) == 3
    for result in results:
        assert len(result.preds) == 2
        for pred in result.preds:
            assert pred.kind == Kind.immunogenicity
            assert 0.0 <= pred.score <= 1.0

    # Grid evaluation matches individual single-peptide, single-allele calls.
    single = DeepImmuno(
        alleles=["HLA-C*12:03"], deepimmuno_home=str(home)
    ).predict(["ELAGIGILTV"])[0].preds[0].score
    assert results[1].preds[1].score == pytest.approx(single, rel=1e-6, abs=1e-6)

    # Unsupported residue raises UnsupportedResidueError.
    with pytest.raises(UnsupportedResidueError):
        predictor.predict(["GILGFVFTU"])


def test_native_model_rescue_tie_breaking_and_fallback():
    pca = np.zeros((21, 12), dtype=np.float32)
    pseudo = {
        "HLA-A*0101": "A" * 46,
        "HLA-A*0201": "C" * 46,
        "HLA-A*0206": "D" * 46,
    }
    weights = {
        key: (
            np.ones(shape, dtype=np.float32)
            if "moving_variance" in key or "gamma" in key
            else np.zeros(shape, dtype=np.float32)
        )
        for key, shape in _REQUIRED_TENSOR_SHAPES.items()
    }
    model = _DeepImmunoNativeModel(pca, pseudo, weights)
    # Within same 2-digit group: 0205 is closer to 0206 than 0201.
    assert model.resolve_hla_pseudosequence("HLA-A*0205") == "D" * 46
    # Unknown 2-digit group 03xx snaps to closest group (02) and takes its first allele (0201).
    assert model.resolve_hla_pseudosequence("HLA-A*0301") == "C" * 46


def test_host_import_and_runtime_check_do_not_load_tensorflow():
    code = (
        "import sys\n"
        "from mhctools import DeepImmuno\n"
        "from mhctools.deepimmuno import deepimmuno_runtime_available\n"
        "assert deepimmuno_runtime_available() is True\n"
        "assert 'tensorflow' not in sys.modules\n"
        "assert 'keras' not in sys.modules\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


# --- construction / validation (no binary needed) ---------------------------

def _stub_home(tmp_path):
    return str(populate_snapshot(tmp_path, "deepimmuno"))


def test_default_kind_and_support(tmp_path):
    predictor = DeepImmuno(
        alleles=["HLA-A*02:01"], deepimmuno_home=_stub_home(tmp_path))
    assert predictor._default_pred_kind() == Kind.immunogenicity
    support = predictor.kind_support()[Kind.immunogenicity]
    assert support["mhc_dependence"] == "single_allele"
    assert support["mhc_class"] == "I"
    assert predictor.supported_kinds == (Kind.immunogenicity,)


def test_rejects_missing_home(tmp_path):
    # An empty directory is not a DeepImmuno checkout.
    with pytest.raises(FileNotFoundError, match="deepimmuno-cnn.py"):
        DeepImmuno(alleles=["HLA-A*02:01"], deepimmuno_home=str(tmp_path))


def test_rejects_no_alleles(tmp_path):
    with pytest.raises(ValueError, match="at least one allele"):
        DeepImmuno(alleles=[], deepimmuno_home=_stub_home(tmp_path))


def test_peptide_length_validation(tmp_path):
    predictor = DeepImmuno(
        alleles=["HLA-A*02:01"], deepimmuno_home=_stub_home(tmp_path))
    # DeepImmuno only scores 9- and 10-mers; an 8mer is rejected before any
    # model loads or runs.
    with pytest.raises(ValueError, match="9- and 10-mers"):
        predictor.predict(["SIINFEK"])
    with pytest.raises(ValueError, match="9- and 10-mers"):
        predictor.predict(["A" * 11])
    # Empty input short-circuits to an empty result list.
    assert predictor.predict([]) == []


# --- end-to-end (requires a DeepImmuno checkout; no TensorFlow needed) ------

try:
    DEEPIMMUNO_HOME = resolve_artifact_path("deepimmuno")
except FileNotFoundError:
    DEEPIMMUNO_HOME = None

requires_deepimmuno = pytest.mark.skipif(
    DEEPIMMUNO_HOME is None,
    reason="DeepImmuno weights not installed (run `mhctools fetch deepimmuno` "
           "or set DEEPIMMUNO_HOME)")


@lru_cache(maxsize=None)
def _legacy_tf_ready():
    tf_python = os.environ.get("DEEPIMMUNO_PYTHON")
    return bool(DEEPIMMUNO_HOME and tf_python) and deepimmuno_runtime_available(tf_python)


requires_deepimmuno_tf = pytest.mark.skipif(
    "not _legacy_tf_ready()",
    reason="Legacy TensorFlow cross-check requires DEEPIMMUNO_HOME and DEEPIMMUNO_PYTHON")


@pytest.mark.requires_external_tool
@requires_deepimmuno
def test_deepimmuno_end_to_end():
    predictor = DeepImmuno(
        alleles=["HLA-A*02:01"], deepimmuno_home=DEEPIMMUNO_HOME)
    peptides = ["NLVPMVATV", "GILGFVFTL"]
    results = predictor.predict(peptides)

    assert len(results) == len(peptides)
    for result, peptide in zip(results, peptides):
        assert result.peptide == peptide
        assert len(result.preds) == 1
        pred = result.preds[0]
        assert pred.kind == Kind.immunogenicity
        assert pred.allele == "HLA-A*02:01"
        assert pred.predictor_name == "deepimmuno"
        assert 0.0 <= pred.score <= 1.0
        assert result.immunogenicity is pred

    # Published DeepImmuno web-tool / reference scores.
    by_peptide = {r.peptide: r.preds[0].score for r in results}
    assert by_peptide["NLVPMVATV"] == pytest.approx(0.9568, abs=1e-3)
    assert by_peptide["GILGFVFTL"] == pytest.approx(0.8872, abs=1e-3)


@pytest.mark.requires_external_tool
@requires_deepimmuno
@pytest.mark.parametrize("peptide,allele,expected", [
    ("FAYEYTVEI", "HLA-C*12:03", 0.7045),
    ("NPTFARLPL", "HLA-B*07:02", 0.2686),
    ("GILGFVFTL", "HLA-A*02:01", 0.8872),
])
def test_deepimmuno_matches_published_web_fixtures(peptide, allele, expected):
    predictor = DeepImmuno(alleles=[allele], deepimmuno_home=DEEPIMMUNO_HOME)
    score = predictor.predict([peptide])[0].immunogenicity.score
    assert score == pytest.approx(expected, abs=1e-4)


@pytest.mark.requires_external_tool
@requires_deepimmuno
def test_deepimmuno_multiple_alleles_per_peptide():
    predictor = DeepImmuno(
        alleles=["HLA-A*02:01", "HLA-B*07:02"], deepimmuno_home=DEEPIMMUNO_HOME)
    results = predictor.predict(["NLVPMVATV", "ELAGIGILTV"])
    assert len(results) == 2
    for result in results:
        preds = result.preds
        assert len(preds) == 2
        assert {p.allele for p in preds} == {"HLA-A*02:01", "HLA-B*07:02"}


@pytest.mark.requires_external_tool
@requires_deepimmuno_tf
def test_deepimmuno_native_matches_upstream_tensorflow():
    alleles = ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*12:03"]
    peptides = ["GILGFVFTL", "NLVPMVATV", "FAYEYTVEI", "ELAGIGILTV"]
    native = DeepImmuno(alleles=alleles, deepimmuno_home=DEEPIMMUNO_HOME)
    upstream = DeepImmuno(
        alleles=alleles,
        deepimmuno_home=DEEPIMMUNO_HOME,
        deepimmuno_python=os.environ["DEEPIMMUNO_PYTHON"],
    )
    native_results = native.predict(peptides)
    upstream_results = upstream.predict(peptides)
    for nat_res, up_res in zip(native_results, upstream_results):
        for nat_pred, up_pred in zip(nat_res.preds, up_res.preds):
            assert nat_pred.allele == up_pred.allele
            assert nat_pred.score == pytest.approx(up_pred.score, abs=1e-5)
