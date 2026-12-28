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

"""Minimal pure-NumPy TFLite FlatBuffer reader and forward-pass evaluator.

Supports the unquantized float32/int32 TFLite v3 graph subset used by
NetTCR-2.2 so :class:`mhctools.NetTCR` runs natively on Python 3.11+ without
``tensorflow``, ``ai-edge-litert``, or ``tflite-runtime``.

Any unsupported operator, tensor dtype, quantization scheme, sparsity layout,
or operator option fails closed with :class:`NotImplementedError`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import struct
from typing import Any

import numpy as np

# TFLite schema v3 file identifier (bytes 4..8 of the FlatBuffer).
_TFLITE_FILE_IDENTIFIER = b"TFL3"
_TFLITE_SCHEMA_VERSION = 3

# BuiltinOperator enum values from tensorflow/lite/schema/schema.fbs.
_OP_CONCATENATION = 2
_OP_CONV_2D = 3
_OP_FULLY_CONNECTED = 9
_OP_LOGISTIC = 14
_OP_RESHAPE = 22
_OP_CUSTOM = 32
_OP_EXPAND_DIMS = 70
_OP_REDUCE_MAX = 82

_OP_NAMES = {
    _OP_CONCATENATION: "CONCATENATION",
    _OP_CONV_2D: "CONV_2D",
    _OP_FULLY_CONNECTED: "FULLY_CONNECTED",
    _OP_LOGISTIC: "LOGISTIC",
    _OP_RESHAPE: "RESHAPE",
    _OP_EXPAND_DIMS: "EXPAND_DIMS",
    _OP_REDUCE_MAX: "REDUCE_MAX",
}

# BuiltinOptions union tags from tensorflow/lite/schema/schema.fbs.
_OPT_NONE = 0
_OPT_CONV_2D = 1
_OPT_FULLY_CONNECTED = 8
_OPT_CONCATENATION = 10
_OPT_RESHAPE = 17
_OPT_REDUCER = 27
_OPT_EXPAND_DIMS = 52

# Padding enum values.
_PADDING_SAME = 0
_PADDING_VALID = 1

# ActivationFunctionType enum values.
_ACT_NONE = 0
_ACT_RELU = 1
_ACT_RELU_N1_TO_1 = 2
_ACT_RELU6 = 3
_ACT_TANH = 4
_SUPPORTED_ACTIVATIONS = frozenset({
    _ACT_NONE,
    _ACT_RELU,
    _ACT_RELU_N1_TO_1,
    _ACT_RELU6,
    _ACT_TANH,
})

# FullyConnectedOptionsWeightsFormat enum values.
_FC_WEIGHTS_DEFAULT = 0

# TensorType enum values supported by this evaluator (little-endian wire format).
_TENSOR_TYPE_TO_DTYPE = {
    0: np.dtype("<f4"),   # FLOAT32
    2: np.dtype("<i4"),   # INT32
    4: np.dtype("<i8"),   # INT64
    6: np.dtype("?"),     # BOOL
    10: np.dtype("<f8"),  # FLOAT64
}


class _FlatBufferTable:
    """Bounds-checked read-only view over one FlatBuffer table."""

    __slots__ = ("_buf", "_pos", "_table_len", "_vtable_len", "_vtable_pos")

    def __init__(self, buf: memoryview, pos: int):
        buf_len = len(buf)
        if pos < 0 or pos + 4 > buf_len:
            raise ValueError("FlatBuffer table offset %d out of bounds" % pos)
        (soffset,) = struct.unpack_from("<i", buf, pos)
        vtable_pos = pos - soffset
        if vtable_pos < 0 or vtable_pos + 4 > buf_len:
            raise ValueError(
                "FlatBuffer vtable offset %d out of bounds" % vtable_pos)
        vtable_len, table_len = struct.unpack_from("<HH", buf, vtable_pos)
        if vtable_len < 4 or vtable_pos + vtable_len > buf_len:
            raise ValueError("FlatBuffer vtable length %d out of bounds" % vtable_len)
        if pos + table_len > buf_len:
            raise ValueError("FlatBuffer table length %d out of bounds" % table_len)
        self._buf = buf
        self._pos = pos
        self._vtable_pos = vtable_pos
        self._vtable_len = vtable_len
        self._table_len = table_len

    def field_pos(self, vtable_offset: int) -> int:
        if vtable_offset >= self._vtable_len:
            return 0
        (field_off,) = struct.unpack_from(
            "<H", self._buf, self._vtable_pos + vtable_offset)
        if field_off == 0:
            return 0
        pos = self._pos + field_off
        if pos > len(self._buf):
            raise ValueError("FlatBuffer field position %d out of bounds" % pos)
        return pos

    def _indirect(self, offset_pos: int) -> int:
        if offset_pos + 4 > len(self._buf):
            raise ValueError(
                "FlatBuffer uoffset at %d out of bounds" % offset_pos)
        (rel,) = struct.unpack_from("<I", self._buf, offset_pos)
        target = offset_pos + rel
        if target > len(self._buf):
            raise ValueError(
                "FlatBuffer indirect target %d out of bounds" % target)
        return target

    def _vector_header(self, vtable_offset: int) -> tuple[int, int]:
        fp = self.field_pos(vtable_offset)
        if fp == 0:
            return 0, 0
        vec_pos = self._indirect(fp)
        if vec_pos + 4 > len(self._buf):
            raise ValueError(
                "FlatBuffer vector header at %d out of bounds" % vec_pos)
        (count,) = struct.unpack_from("<I", self._buf, vec_pos)
        return vec_pos + 4, count

    def get_scalar(self, vtable_offset: int, fmt: str, default: Any) -> Any:
        fp = self.field_pos(vtable_offset)
        if fp == 0:
            return default
        size = struct.calcsize(fmt)
        if fp + size > len(self._buf):
            raise ValueError("FlatBuffer scalar at %d out of bounds" % fp)
        return struct.unpack_from(fmt, self._buf, fp)[0]

    def get_bool(self, vtable_offset: int, default: bool = False) -> bool:
        return bool(self.get_scalar(vtable_offset, "<B", int(default)))

    def get_string(self, vtable_offset: int) -> str | None:
        fp = self.field_pos(vtable_offset)
        if fp == 0:
            return None
        str_pos = self._indirect(fp)
        if str_pos + 4 > len(self._buf):
            raise ValueError(
                "FlatBuffer string header at %d out of bounds" % str_pos)
        (length,) = struct.unpack_from("<I", self._buf, str_pos)
        start = str_pos + 4
        end = start + length
        if end > len(self._buf):
            raise ValueError("FlatBuffer string at %d out of bounds" % start)
        return bytes(self._buf[start:end]).decode("utf-8")

    def get_table(self, vtable_offset: int) -> _FlatBufferTable | None:
        fp = self.field_pos(vtable_offset)
        if fp == 0:
            return None
        return _FlatBufferTable(self._buf, self._indirect(fp))

    def get_int32_tuple(self, vtable_offset: int) -> tuple[int, ...]:
        start, count = self._vector_header(vtable_offset)
        if count == 0:
            return ()
        end = start + 4 * count
        if end > len(self._buf):
            raise ValueError("FlatBuffer int32 vector at %d out of bounds" % start)
        return struct.unpack_from("<%di" % count, self._buf, start)

    def get_bytes(self, vtable_offset: int) -> memoryview:
        start, count = self._vector_header(vtable_offset)
        if count == 0:
            return memoryview(b"")
        end = start + count
        if end > len(self._buf):
            raise ValueError("FlatBuffer byte vector at %d out of bounds" % start)
        return self._buf[start:end]

    def get_vector_length(self, vtable_offset: int) -> int:
        _, count = self._vector_header(vtable_offset)
        return count

    def get_table_list(self, vtable_offset: int) -> list[_FlatBufferTable]:
        start, count = self._vector_header(vtable_offset)
        if count == 0:
            return []
        end = start + 4 * count
        if end > len(self._buf):
            raise ValueError("FlatBuffer table vector at %d out of bounds" % start)
        return [
            _FlatBufferTable(self._buf, self._indirect(start + 4 * i))
            for i in range(count)
        ]


@dataclass(frozen=True)
class _TensorDef:
    index: int
    name: str
    shape: tuple[int, ...]
    shape_signature: tuple[int, ...]
    dtype: np.dtype
    buffer_index: int
    constant: np.ndarray | None


@dataclass(frozen=True)
class _OpDef:
    opcode: int
    op_name: str
    inputs: tuple[int, ...]
    outputs: tuple[int, ...]
    options: dict[str, Any]


@dataclass(frozen=True)
class _SubGraphDef:
    name: str
    tensors: tuple[_TensorDef, ...]
    inputs: tuple[int, ...]
    outputs: tuple[int, ...]
    operators: tuple[_OpDef, ...]


def _parse_operator_options(
        opcode: int,
        op_name: str,
        options_type: int,
        options_table: _FlatBufferTable | None) -> dict[str, Any]:
    if opcode == _OP_CONV_2D:
        if options_type != _OPT_CONV_2D or options_table is None:
            raise NotImplementedError(
                "CONV_2D requires Conv2DOptions (got options_type=%d)"
                % options_type)
        padding = options_table.get_scalar(4, "<b", _PADDING_SAME)
        stride_w = options_table.get_scalar(6, "<i", 0)
        stride_h = options_table.get_scalar(8, "<i", 0)
        fused_act = options_table.get_scalar(10, "<b", _ACT_NONE)
        dilation_w = options_table.get_scalar(12, "<i", 1)
        dilation_h = options_table.get_scalar(14, "<i", 1)
        quantized_bias_type = options_table.get_scalar(16, "<b", 0)
        if padding not in (_PADDING_SAME, _PADDING_VALID):
            raise NotImplementedError("Unsupported CONV_2D padding=%d" % padding)
        if stride_w < 1 or stride_h < 1:
            raise ValueError(
                "Invalid CONV_2D strides (%d, %d)" % (stride_h, stride_w))
        if dilation_w < 1 or dilation_h < 1:
            raise ValueError(
                "Invalid CONV_2D dilations (%d, %d)" % (dilation_h, dilation_w))
        if fused_act not in _SUPPORTED_ACTIVATIONS:
            raise NotImplementedError(
                "Unsupported CONV_2D fused activation=%d" % fused_act)
        if quantized_bias_type != 0:
            raise NotImplementedError(
                "Unsupported CONV_2D quantized_bias_type=%d"
                % quantized_bias_type)
        return {
            "padding": padding,
            "stride_w": stride_w,
            "stride_h": stride_h,
            "fused_activation": fused_act,
            "dilation_w": dilation_w,
            "dilation_h": dilation_h,
        }

    if opcode == _OP_FULLY_CONNECTED:
        if options_type != _OPT_FULLY_CONNECTED or options_table is None:
            raise NotImplementedError(
                "FULLY_CONNECTED requires FullyConnectedOptions "
                "(got options_type=%d)" % options_type)
        fused_act = options_table.get_scalar(4, "<b", _ACT_NONE)
        weights_format = options_table.get_scalar(6, "<b", _FC_WEIGHTS_DEFAULT)
        keep_num_dims = options_table.get_bool(8, False)
        asym_quant = options_table.get_bool(10, False)
        quantized_bias_type = options_table.get_scalar(12, "<b", 0)
        if fused_act not in _SUPPORTED_ACTIVATIONS:
            raise NotImplementedError(
                "Unsupported FULLY_CONNECTED fused activation=%d" % fused_act)
        if weights_format != _FC_WEIGHTS_DEFAULT:
            raise NotImplementedError(
                "Unsupported FULLY_CONNECTED weights_format=%d"
                % weights_format)
        if asym_quant:
            raise NotImplementedError(
                "Unsupported FULLY_CONNECTED asymmetric_quantize_inputs=True")
        if quantized_bias_type != 0:
            raise NotImplementedError(
                "Unsupported FULLY_CONNECTED quantized_bias_type=%d"
                % quantized_bias_type)
        return {
            "fused_activation": fused_act,
            "keep_num_dims": keep_num_dims,
        }

    if opcode == _OP_CONCATENATION:
        if options_type != _OPT_CONCATENATION or options_table is None:
            raise NotImplementedError(
                "CONCATENATION requires ConcatenationOptions "
                "(got options_type=%d)" % options_type)
        axis = options_table.get_scalar(4, "<i", 0)
        fused_act = options_table.get_scalar(6, "<b", _ACT_NONE)
        if fused_act not in _SUPPORTED_ACTIVATIONS:
            raise NotImplementedError(
                "Unsupported CONCATENATION fused activation=%d" % fused_act)
        return {
            "axis": axis,
            "fused_activation": fused_act,
        }

    if opcode == _OP_REDUCE_MAX:
        if options_type not in (_OPT_NONE, _OPT_REDUCER):
            raise NotImplementedError(
                "Unsupported REDUCE_MAX options_type=%d" % options_type)
        keep_dims = (
            options_table.get_bool(4, False)
            if options_type == _OPT_REDUCER and options_table is not None
            else False
        )
        return {"keep_dims": keep_dims}

    if opcode == _OP_RESHAPE:
        if options_type not in (_OPT_NONE, _OPT_RESHAPE):
            raise NotImplementedError(
                "Unsupported RESHAPE options_type=%d" % options_type)
        new_shape = (
            options_table.get_int32_tuple(4)
            if options_type == _OPT_RESHAPE and options_table is not None
            else None
        )
        return {"new_shape": new_shape}

    if opcode == _OP_EXPAND_DIMS:
        if options_type not in (_OPT_NONE, _OPT_EXPAND_DIMS):
            raise NotImplementedError(
                "Unsupported EXPAND_DIMS options_type=%d" % options_type)
        return {}

    if opcode == _OP_LOGISTIC:
        if options_type != _OPT_NONE:
            raise NotImplementedError(
                "Unsupported LOGISTIC options_type=%d" % options_type)
        return {}

    raise NotImplementedError("Unsupported TFLite operator %s" % op_name)


def _parse_tflite_model(data: bytes) -> _SubGraphDef:
    buf = memoryview(data)
    if len(buf) < 8:
        raise ValueError("TFLite FlatBuffer is truncated (%d bytes)" % len(buf))
    if bytes(buf[4:8]) != _TFLITE_FILE_IDENTIFIER:
        raise ValueError(
            "Not a TFLite v3 FlatBuffer (expected identifier %r, got %r)"
            % (_TFLITE_FILE_IDENTIFIER, bytes(buf[4:8])))

    (root_pos,) = struct.unpack_from("<I", buf, 0)
    model = _FlatBufferTable(buf, root_pos)

    version = model.get_scalar(4, "<I", 0)
    if version != _TFLITE_SCHEMA_VERSION:
        raise NotImplementedError(
            "Unsupported TFLite schema version %d (expected %d)"
            % (version, _TFLITE_SCHEMA_VERSION))

    # OperatorCode table list.
    opcodes: list[tuple[int, str | None]] = []
    for oc in model.get_table_list(6):
        deprecated_code = oc.get_scalar(4, "<b", 0)
        custom_code = oc.get_string(6)
        builtin_code = oc.get_scalar(10, "<i", 0)
        code = builtin_code if builtin_code != 0 else int(deprecated_code)
        opcodes.append((code, custom_code))

    # Buffers table list.
    raw_buffers: list[memoryview] = []
    for b_tab in model.get_table_list(12):
        inline_data = b_tab.get_bytes(4)
        if len(inline_data) > 0:
            raw_buffers.append(inline_data)
            continue
        offset = b_tab.get_scalar(6, "<Q", 0)
        size = b_tab.get_scalar(8, "<Q", 0)
        if size > 0:
            end = offset + size
            if end > len(buf):
                raise ValueError(
                    "TFLite out-of-line buffer [%d:%d] out of bounds"
                    % (offset, end))
            raw_buffers.append(buf[offset:end])
        else:
            raw_buffers.append(memoryview(b""))

    subgraphs = model.get_table_list(8)
    if len(subgraphs) != 1:
        raise NotImplementedError(
            "Expected exactly 1 TFLite subgraph, found %d" % len(subgraphs))
    sg = subgraphs[0]

    # Tensors.
    tensors: list[_TensorDef] = []
    for idx, t_tab in enumerate(sg.get_table_list(4)):
        shape = t_tab.get_int32_tuple(4)
        type_code = t_tab.get_scalar(6, "<b", 0)
        buffer_index = t_tab.get_scalar(8, "<I", 0)
        name = t_tab.get_string(10) or ""
        quant = t_tab.get_table(12)
        if quant is not None:
            has_scale = quant.get_vector_length(8) > 0
            has_zp = quant.get_vector_length(10) > 0
            details_type = quant.get_scalar(12, "<B", 0)
            if has_scale or has_zp or details_type != 0:
                raise NotImplementedError(
                    "Quantized TFLite tensors are not supported (tensor %r)"
                    % name)
        if t_tab.get_bool(14, False):
            raise NotImplementedError(
                "Variable TFLite tensors are not supported (tensor %r)" % name)
        if t_tab.get_table(16) is not None:
            raise NotImplementedError(
                "Sparse TFLite tensors are not supported (tensor %r)" % name)
        shape_sig = t_tab.get_int32_tuple(18) or shape

        if type_code not in _TENSOR_TYPE_TO_DTYPE:
            raise NotImplementedError(
                "Unsupported TFLite tensor type code %d (tensor %r)"
                % (type_code, name))
        wire_dtype = _TENSOR_TYPE_TO_DTYPE[type_code]
        native_dtype = wire_dtype.newbyteorder("=")

        if buffer_index >= len(raw_buffers):
            raise ValueError(
                "Tensor %r references out-of-range buffer %d"
                % (name, buffer_index))
        raw = raw_buffers[buffer_index]
        constant: np.ndarray | None = None
        if len(raw) > 0:
            if any(d < 0 for d in shape):
                raise ValueError(
                    "Constant tensor %r has negative dimension in shape %r"
                    % (name, shape))
            n_elems = 1
            for d in shape:
                n_elems *= d
            expected_bytes = n_elems * wire_dtype.itemsize
            if len(raw) != expected_bytes:
                raise ValueError(
                    "Buffer size mismatch for tensor %r: expected %d bytes, "
                    "got %d" % (name, expected_bytes, len(raw)))
            arr = np.frombuffer(raw, dtype=wire_dtype).reshape(shape)
            constant = np.ascontiguousarray(arr.astype(native_dtype, copy=True))

        tensors.append(_TensorDef(
            index=idx,
            name=name,
            shape=shape,
            shape_signature=shape_sig,
            dtype=native_dtype,
            buffer_index=buffer_index,
            constant=constant,
        ))

    sg_inputs = sg.get_int32_tuple(6)
    sg_outputs = sg.get_int32_tuple(8)

    # Operators.
    operators: list[_OpDef] = []
    for op_tab in sg.get_table_list(10):
        opcode_idx = op_tab.get_scalar(4, "<I", 0)
        if opcode_idx >= len(opcodes):
            raise ValueError(
                "Operator references out-of-range opcode index %d" % opcode_idx)
        code, custom_code = opcodes[opcode_idx]
        if code == _OP_CUSTOM or custom_code:
            raise NotImplementedError(
                "Unsupported custom TFLite operator %r" % (custom_code or "",))
        if code not in _OP_NAMES:
            raise NotImplementedError(
                "Unsupported TFLite builtin operator code %d" % code)
        op_name = _OP_NAMES[code]

        if len(op_tab.get_bytes(14)) > 0:
            raise NotImplementedError(
                "Custom options are not supported for operator %s" % op_name)
        if op_tab.get_scalar(26, "<B", 0) != 0:
            raise NotImplementedError(
                "BuiltinOptions2 is not supported for operator %s" % op_name)

        op_inputs = op_tab.get_int32_tuple(6)
        op_outputs = op_tab.get_int32_tuple(8)
        options_type = op_tab.get_scalar(10, "<B", 0)
        options_table = op_tab.get_table(12)
        options = _parse_operator_options(
            code, op_name, options_type, options_table)

        operators.append(_OpDef(
            opcode=code,
            op_name=op_name,
            inputs=op_inputs,
            outputs=op_outputs,
            options=options,
        ))

    return _SubGraphDef(
        name=sg.get_string(12) or "",
        tensors=tuple(tensors),
        inputs=sg_inputs,
        outputs=sg_outputs,
        operators=tuple(operators),
    )


def _apply_activation(x: np.ndarray, activation: int) -> np.ndarray:
    if activation == _ACT_NONE:
        return x
    if activation == _ACT_RELU:
        return np.maximum(x, np.zeros((), dtype=x.dtype))
    if activation == _ACT_RELU_N1_TO_1:
        return np.clip(
            x,
            np.array(-1.0, dtype=x.dtype),
            np.array(1.0, dtype=x.dtype))
    if activation == _ACT_RELU6:
        return np.clip(
            x,
            np.array(0.0, dtype=x.dtype),
            np.array(6.0, dtype=x.dtype))
    if activation == _ACT_TANH:
        return np.tanh(x)
    raise NotImplementedError("Unsupported fused activation=%d" % activation)


def _eval_conv2d(
        x: np.ndarray,
        weights: np.ndarray,
        bias: np.ndarray | None,
        options: dict[str, Any]) -> np.ndarray:
    # NHWC input (N, H_in, W_in, C_in), OHWI weights (C_out, K_h, K_w, C_in).
    if x.ndim != 4 or weights.ndim != 4:
        raise ValueError(
            "CONV_2D expects 4-D input and weights, got %r and %r"
            % (x.shape, weights.shape))
    n, h_in, w_in, c_in = x.shape
    c_out, k_h, k_w, w_c_in = weights.shape
    if c_in != w_c_in:
        raise ValueError(
            "CONV_2D channel mismatch: input has %d, filter expects %d"
            % (c_in, w_c_in))

    stride_h = options["stride_h"]
    stride_w = options["stride_w"]
    dilation_h = options["dilation_h"]
    dilation_w = options["dilation_w"]
    padding = options["padding"]

    eff_kh = (k_h - 1) * dilation_h + 1
    eff_kw = (k_w - 1) * dilation_w + 1

    if padding == _PADDING_VALID:
        h_out = (h_in - eff_kh) // stride_h + 1
        w_out = (w_in - eff_kw) // stride_w + 1
        pad_top = pad_bottom = pad_left = pad_right = 0
    else:
        h_out = (h_in + stride_h - 1) // stride_h
        w_out = (w_in + stride_w - 1) // stride_w
        pad_h = max((h_out - 1) * stride_h + eff_kh - h_in, 0)
        pad_w = max((w_out - 1) * stride_w + eff_kw - w_in, 0)
        pad_top = pad_h // 2
        pad_bottom = pad_h - pad_top
        pad_left = pad_w // 2
        pad_right = pad_w - pad_left

    if pad_top or pad_bottom or pad_left or pad_right:
        x_padded = np.pad(
            x,
            ((0, 0), (pad_top, pad_bottom), (pad_left, pad_right), (0, 0)),
            mode="constant",
        )
    else:
        x_padded = x

    # sliding_window_view appends window dimensions at the end:
    # (N, H_slide, W_slide, C_in, eff_kh, eff_kw).
    kernel_2d = weights.reshape(c_out, k_h * k_w * c_in)
    bytes_per_sample = h_out * w_out * k_h * k_w * c_in * x_padded.itemsize
    max_chunk_bytes = 32 * 1024 * 1024
    if n > 1 and n * bytes_per_sample > max_chunk_bytes:
        chunk_size = max(1, max_chunk_bytes // max(bytes_per_sample, 1))
        out = np.empty((n, h_out, w_out, c_out), dtype=x_padded.dtype)
        for start in range(0, n, chunk_size):
            stop = min(start + chunk_size, n)
            windows = np.lib.stride_tricks.sliding_window_view(
                x_padded[start:stop], (eff_kh, eff_kw), axis=(1, 2))
            windows = windows[
                :, ::stride_h, ::stride_w, :, ::dilation_h, ::dilation_w]
            cols = np.ascontiguousarray(
                windows.transpose(0, 1, 2, 4, 5, 3)).reshape(
                    (stop - start) * h_out * w_out, k_h * k_w * c_in)
            chunk_out = np.matmul(cols, kernel_2d.T).reshape(
                stop - start, h_out, w_out, c_out)
            if bias is not None:
                chunk_out = chunk_out + bias
            out[start:stop] = _apply_activation(
                chunk_out, options["fused_activation"])
        return out

    windows = np.lib.stride_tricks.sliding_window_view(
        x_padded, (eff_kh, eff_kw), axis=(1, 2))
    windows = windows[
        :, ::stride_h, ::stride_w, :, ::dilation_h, ::dilation_w]
    # Reorder to (N, H_out, W_out, K_h, K_w, C_in) matching OHWI filter layout.
    cols = np.ascontiguousarray(
        windows.transpose(0, 1, 2, 4, 5, 3)).reshape(
            n * h_out * w_out, k_h * k_w * c_in)
    out = np.matmul(cols, kernel_2d.T).reshape(n, h_out, w_out, c_out)
    if bias is not None:
        out = out + bias
    return _apply_activation(out, options["fused_activation"])


def _eval_fully_connected(
        x: np.ndarray,
        weights: np.ndarray,
        bias: np.ndarray | None,
        options: dict[str, Any]) -> np.ndarray:
    if weights.ndim != 2:
        raise ValueError(
            "FULLY_CONNECTED expects 2-D weights, got %r" % (weights.shape,))
    c_out, c_in = weights.shape
    if options["keep_num_dims"]:
        if x.shape[-1] != c_in:
            raise ValueError(
                "FULLY_CONNECTED input last dim %d != weights in_dim %d"
                % (x.shape[-1], c_in))
        out = np.matmul(x, weights.T)
    else:
        x2d = x.reshape(-1, c_in)
        out = np.matmul(x2d, weights.T)
    if bias is not None:
        out = out + bias
    return _apply_activation(out, options["fused_activation"])


def _eval_logistic(x: np.ndarray) -> np.ndarray:
    x64 = x.astype(np.float64, copy=False)
    out = np.empty_like(x64)
    pos = x64 >= 0.0
    out[pos] = 1.0 / (1.0 + np.exp(-x64[pos]))
    exp_neg = np.exp(x64[~pos])
    out[~pos] = exp_neg / (1.0 + exp_neg)
    return out.astype(x.dtype, copy=False)


class NumpyTFLiteInterpreter:
    """Pure-NumPy TFLite interpreter compatible with the TFLite Interpreter API.

    Supports both the standard stateful TFLite API
    (``resize_tensor_input`` / ``allocate_tensors`` / ``set_tensor`` /
    ``invoke`` / ``get_tensor``) and a stateless :meth:`run` method.
    """

    def __init__(
            self,
            model_path: str | Path | None = None,
            model_content: bytes | None = None):
        if (model_path is None) == (model_content is None):
            raise ValueError(
                "Provide exactly one of model_path or model_content")
        if model_path is not None:
            model_content = Path(model_path).read_bytes()
        assert model_content is not None
        self._graph = _parse_tflite_model(model_content)
        self._input_set = frozenset(self._graph.inputs)
        self._resized_shapes: dict[int, tuple[int, ...]] = {}
        self._output_shapes: dict[int, tuple[int, ...]] = {}
        self._allocated = False
        self._state: dict[int, np.ndarray] = {}

    def _tensor_detail(self, idx: int) -> dict[str, Any]:
        t = self._graph.tensors[idx]
        shape = self._resized_shapes.get(
            idx, self._output_shapes.get(idx, t.shape))
        return {
            "name": t.name,
            "index": t.index,
            "shape": np.array(shape, dtype=np.int32),
            "shape_signature": np.array(t.shape_signature, dtype=np.int32),
            "dtype": t.dtype.type,
            "quantization": (0.0, 0),
        }

    def get_input_details(self) -> list[dict[str, Any]]:
        return [self._tensor_detail(idx) for idx in self._graph.inputs]

    def get_output_details(self) -> list[dict[str, Any]]:
        return [self._tensor_detail(idx) for idx in self._graph.outputs]

    def resize_tensor_input(
            self,
            input_index: int,
            tensor_size: list[int] | tuple[int, ...],
            strict: bool = False) -> None:
        del strict
        if input_index < 0 or input_index >= len(self._graph.tensors):
            raise ValueError("Tensor index %d out of range" % input_index)
        self._resized_shapes[input_index] = tuple(int(d) for d in tensor_size)
        self._output_shapes.clear()
        self._allocated = False

    def allocate_tensors(self) -> None:
        self._state = {}
        self._output_shapes = {}
        if self._resized_shapes:
            leading_dims = {
                shape[0]
                for idx, shape in self._resized_shapes.items()
                if idx in self._input_set and len(shape) >= 1
            }
            if len(leading_dims) == 1:
                batch_dim = next(iter(leading_dims))
                for out_idx in self._graph.outputs:
                    out_shape = self._graph.tensors[out_idx].shape
                    if len(out_shape) >= 1:
                        self._output_shapes[out_idx] = (batch_dim, *out_shape[1:])
        self._allocated = True

    def set_tensor(self, tensor_index: int, value: np.ndarray) -> None:
        if not self._allocated:
            raise RuntimeError(
                "allocate_tensors() must be called before set_tensor()")
        if tensor_index < 0 or tensor_index >= len(self._graph.tensors):
            raise ValueError("Tensor index %d out of range" % tensor_index)
        t = self._graph.tensors[tensor_index]
        arr = np.asarray(value, dtype=t.dtype)
        expected_shape = self._resized_shapes.get(tensor_index, t.shape)
        if expected_shape and tuple(arr.shape) != expected_shape:
            raise ValueError(
                "Tensor %r expected shape %r, got %r"
                % (t.name, expected_shape, tuple(arr.shape)))
        self._state[tensor_index] = arr

    def get_tensor(self, tensor_index: int) -> np.ndarray:
        if tensor_index in self._state:
            return self._state[tensor_index].copy()
        if 0 <= tensor_index < len(self._graph.tensors):
            const = self._graph.tensors[tensor_index].constant
            if const is not None:
                return const.copy()
        raise ValueError("Tensor %d has no value" % tensor_index)

    def invoke(self) -> None:
        if not self._allocated:
            raise RuntimeError(
                "allocate_tensors() must be called before invoke()")
        inputs = {
            idx: self._state[idx]
            for idx in self._graph.inputs
            if idx in self._state
        }
        outputs = self.run(inputs)
        for out_idx, arr in outputs.items():
            self._output_shapes[out_idx] = tuple(int(d) for d in arr.shape)
        self._state.update(outputs)

    def run(self, feed_dict: dict[int, np.ndarray]) -> dict[int, np.ndarray]:
        """Execute a stateless forward pass and return output tensors by index."""
        values: dict[int, np.ndarray] = {}
        for idx in self._graph.inputs:
            if idx not in feed_dict:
                raise ValueError(
                    "Missing required input tensor %d (%r)"
                    % (idx, self._graph.tensors[idx].name))
            t = self._graph.tensors[idx]
            arr = np.asarray(feed_dict[idx], dtype=t.dtype)
            resized = self._resized_shapes.get(idx)
            if resized is not None:
                if tuple(arr.shape) != resized:
                    raise ValueError(
                        "Input tensor %r expected resized shape %r, got %r"
                        % (t.name, resized, tuple(arr.shape)))
            else:
                if len(t.shape_signature) != arr.ndim:
                    raise ValueError(
                        "Input tensor %r expected rank %d, got shape %r"
                        % (t.name, len(t.shape_signature), tuple(arr.shape)))
                for expected_dim, got_dim in zip(t.shape_signature, arr.shape):
                    if expected_dim >= 0 and expected_dim != got_dim:
                        raise ValueError(
                            "Input tensor %r expected shape matching %r, got %r"
                            % (t.name, t.shape_signature, tuple(arr.shape)))
            values[idx] = arr

        def resolve(tensor_idx: int) -> np.ndarray | None:
            if tensor_idx < 0:
                return None
            if tensor_idx in values:
                return values[tensor_idx]
            const = self._graph.tensors[tensor_idx].constant
            if const is not None:
                return const
            raise RuntimeError(
                "Tensor %d (%r) referenced before computation"
                % (tensor_idx, self._graph.tensors[tensor_idx].name))

        for op in self._graph.operators:
            code = op.opcode
            if code == _OP_EXPAND_DIMS:
                x = resolve(op.inputs[0])
                axis_arr = resolve(op.inputs[1])
                assert x is not None and axis_arr is not None
                axis = int(axis_arr.item())
                out = np.expand_dims(x, axis=axis)
            elif code == _OP_CONV_2D:
                x = resolve(op.inputs[0])
                w = resolve(op.inputs[1])
                b = resolve(op.inputs[2]) if len(op.inputs) > 2 else None
                assert x is not None and w is not None
                out = _eval_conv2d(x, w, b, op.options)
            elif code == _OP_RESHAPE:
                x = resolve(op.inputs[0])
                assert x is not None
                shape_tensor = (
                    resolve(op.inputs[1]) if len(op.inputs) > 1 else None
                )
                if shape_tensor is not None:
                    new_shape = tuple(
                        int(d) for d in shape_tensor.reshape(-1))
                elif op.options["new_shape"] is not None:
                    new_shape = op.options["new_shape"]
                else:
                    raise ValueError("RESHAPE has no target shape")
                out = np.reshape(x, new_shape)
            elif code == _OP_REDUCE_MAX:
                x = resolve(op.inputs[0])
                axes_arr = resolve(op.inputs[1])
                assert x is not None and axes_arr is not None
                raw_axes = [int(a) for a in axes_arr.reshape(-1)]
                normalized_axes = []
                for axis in raw_axes:
                    if axis < -x.ndim or axis >= x.ndim:
                        raise ValueError(
                            "REDUCE_MAX axis %d out of bounds for rank %d"
                            % (axis, x.ndim))
                    norm = axis % x.ndim
                    if norm not in normalized_axes:
                        normalized_axes.append(norm)
                out = np.max(
                    x, axis=tuple(normalized_axes), keepdims=op.options["keep_dims"])
            elif code == _OP_CONCATENATION:
                raw_tensors = [resolve(i) for i in op.inputs]
                if any(t is None for t in raw_tensors):
                    raise ValueError("CONCATENATION received missing tensor")
                tensors_in = [t for t in raw_tensors if t is not None]
                out = np.concatenate(tensors_in, axis=int(op.options["axis"]))
                out = _apply_activation(out, op.options["fused_activation"])
            elif code == _OP_FULLY_CONNECTED:
                x = resolve(op.inputs[0])
                w = resolve(op.inputs[1])
                b = resolve(op.inputs[2]) if len(op.inputs) > 2 else None
                assert x is not None and w is not None
                out = _eval_fully_connected(x, w, b, op.options)
            elif code == _OP_LOGISTIC:
                x = resolve(op.inputs[0])
                assert x is not None
                out = _eval_logistic(x)
            else:
                raise NotImplementedError(
                    "Unsupported TFLite operator %s" % op.op_name)

            values[op.outputs[0]] = out

        outputs: dict[int, np.ndarray] = {}
        for idx in self._graph.outputs:
            resolved = resolve(idx)
            assert resolved is not None
            outputs[idx] = resolved
        return outputs
