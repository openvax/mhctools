# Copyright (c) 2026. Mount Sinai School of Medicine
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

"""Minimal pure-Python reader for TensorFlow v2 checkpoints.

TensorFlow v2 checkpoints consist of a LevelDB SSTable ``<prefix>.index``
whose values are ``BundleEntryProto`` protobuf messages indexing raw
little-endian tensor payloads stored in ``<prefix>.data-XXXXX-of-YYYYY``
shards. Reading those files directly lets mhctools execute small MIT-licensed
models such as DeepImmuno in-process with NumPy, without requiring a legacy
TensorFlow / Keras 2 runtime.
"""

from pathlib import Path
import struct

import numpy as np

# LevelDB SSTable footer magic (8 bytes, little-endian).
_LEVELDB_TABLE_MAGIC = 0xDB4775248B80FB57
_FOOTER_SIZE = 48

# TensorFlow DataType enum values -> little-endian NumPy dtypes.
_TF_DTYPES = {
    1: np.dtype("<f4"),   # DT_FLOAT
    2: np.dtype("<f8"),   # DT_DOUBLE
    3: np.dtype("<i4"),   # DT_INT32
    4: np.dtype("<u1"),   # DT_UINT8
    5: np.dtype("<i2"),   # DT_INT16
    6: np.dtype("<i1"),   # DT_INT8
    9: np.dtype("<i8"),   # DT_INT64
    10: np.dtype("?"),    # DT_BOOL
    19: np.dtype("<f2"),  # DT_HALF
}


def _read_varint(buf: bytes, pos: int) -> tuple[int, int]:
    value = 0
    shift = 0
    length = len(buf)
    while pos < length:
        byte = buf[pos]
        pos += 1
        value |= (byte & 0x7F) << shift
        if not (byte & 0x80):
            return value, pos
        shift += 7
        if shift > 70:
            raise ValueError("Corrupt varint in TensorFlow checkpoint index")
    raise ValueError("Truncated varint in TensorFlow checkpoint index")


def _snappy_decompress(src: bytes) -> bytes:
    """Decompress a raw Snappy-compressed LevelDB SSTable block."""
    expected_len, pos = _read_varint(src, 0)
    out = bytearray()
    src_len = len(src)
    while pos < src_len:
        tag = src[pos]
        pos += 1
        kind = tag & 0x03
        if kind == 0:
            length = tag >> 2
            if length < 60:
                length += 1
            else:
                extra = length - 59
                if pos + extra > src_len:
                    raise ValueError("Truncated Snappy literal length")
                length = int.from_bytes(src[pos:pos + extra], "little") + 1
                pos += extra
            if pos + length > src_len:
                raise ValueError("Truncated Snappy literal payload")
            out.extend(src[pos:pos + length])
            pos += length
        else:
            if kind == 1:
                if pos >= src_len:
                    raise ValueError("Truncated Snappy 1-byte copy")
                length = ((tag >> 2) & 0x07) + 4
                offset = ((tag & 0xE0) << 3) | src[pos]
                pos += 1
            elif kind == 2:
                if pos + 2 > src_len:
                    raise ValueError("Truncated Snappy 2-byte copy")
                length = (tag >> 2) + 1
                offset = int.from_bytes(src[pos:pos + 2], "little")
                pos += 2
            else:
                if pos + 4 > src_len:
                    raise ValueError("Truncated Snappy 4-byte copy")
                length = (tag >> 2) + 1
                offset = int.from_bytes(src[pos:pos + 4], "little")
                pos += 4
            if offset == 0 or offset > len(out):
                raise ValueError(
                    "Invalid Snappy copy offset %d (output size %d)"
                    % (offset, len(out)))
            if offset >= length:
                start = len(out) - offset
                out.extend(out[start:start + length])
            else:
                for _ in range(length):
                    out.append(out[-offset])
    if len(out) != expected_len:
        raise ValueError(
            "Snappy decompressed size %d != expected %d"
            % (len(out), expected_len))
    return bytes(out)


def _read_sstable_block(raw: bytes, offset: int, size: int) -> bytes:
    if offset < 0 or size < 0 or offset + size + 1 > len(raw):
        raise ValueError(
            "SSTable block (%d, %d) out of bounds for %d-byte index"
            % (offset, size, len(raw)))
    payload = raw[offset:offset + size]
    compression = raw[offset + size]
    if compression == 0:
        return payload
    if compression == 1:
        return _snappy_decompress(payload)
    raise ValueError("Unsupported SSTable block compression type %d" % compression)


def _iter_block_entries(block: bytes):
    if len(block) < 4:
        raise ValueError("Truncated SSTable block")
    num_restarts = struct.unpack_from("<I", block, len(block) - 4)[0]
    limit = len(block) - 4 - 4 * num_restarts
    if limit < 0:
        raise ValueError("Invalid SSTable restart count %d" % num_restarts)
    pos = 0
    last_key = b""
    while pos < limit:
        shared, pos = _read_varint(block, pos)
        non_shared, pos = _read_varint(block, pos)
        val_len, pos = _read_varint(block, pos)
        if shared > len(last_key) or pos + non_shared + val_len > limit:
            raise ValueError("Corrupt SSTable block entry")
        key = last_key[:shared] + block[pos:pos + non_shared]
        pos += non_shared
        val = block[pos:pos + val_len]
        pos += val_len
        last_key = key
        yield key, val


def _iter_sstable(raw: bytes):
    if len(raw) < _FOOTER_SIZE:
        raise ValueError("Truncated LevelDB SSTable index")
    magic = struct.unpack_from("<Q", raw, len(raw) - 8)[0]
    if magic != _LEVELDB_TABLE_MAGIC:
        raise ValueError(
            "Invalid TensorFlow checkpoint index magic: 0x%016x" % magic)
    footer = raw[-_FOOTER_SIZE:]
    # Footer holds two BlockHandles: metaindex_handle followed by index_handle.
    _, pos = _read_varint(footer, 0)
    _, pos = _read_varint(footer, pos)
    index_offset, pos = _read_varint(footer, pos)
    index_size, _ = _read_varint(footer, pos)
    index_block = _read_sstable_block(raw, index_offset, index_size)
    for _, handle in _iter_block_entries(index_block):
        block_offset, bp = _read_varint(handle, 0)
        block_size, _ = _read_varint(handle, bp)
        data_block = _read_sstable_block(raw, block_offset, block_size)
        yield from _iter_block_entries(data_block)


def _skip_protobuf_field(buf: bytes, pos: int, wire: int) -> int:
    if wire == 0:
        _, pos = _read_varint(buf, pos)
        return pos
    if wire == 1:
        if pos + 8 > len(buf):
            raise ValueError("Truncated 64-bit protobuf field")
        return pos + 8
    if wire == 2:
        length, pos = _read_varint(buf, pos)
        if length < 0 or pos + length > len(buf):
            raise ValueError("Truncated length-delimited protobuf field")
        return pos + length
    if wire == 5:
        if pos + 4 > len(buf):
            raise ValueError("Truncated 32-bit protobuf field")
        return pos + 4
    raise ValueError("Unsupported protobuf wire type %d" % wire)


def _parse_tensor_shape(buf: bytes) -> tuple[int, ...]:
    dims = []
    pos = 0
    while pos < len(buf):
        tag, pos = _read_varint(buf, pos)
        field, wire = tag >> 3, tag & 7
        if field == 2 and wire == 2:
            dim_len, pos = _read_varint(buf, pos)
            if dim_len < 0 or pos + dim_len > len(buf):
                raise ValueError("Truncated TensorShapeProto dim message")
            dim_buf = buf[pos:pos + dim_len]
            pos += dim_len
            dpos = 0
            dim_size = 0
            while dpos < len(dim_buf):
                dtag, dpos = _read_varint(dim_buf, dpos)
                dfield, dwire = dtag >> 3, dtag & 7
                if dfield == 1 and dwire == 0:
                    dim_size, dpos = _read_varint(dim_buf, dpos)
                else:
                    dpos = _skip_protobuf_field(dim_buf, dpos, dwire)
            dims.append(dim_size)
        else:
            pos = _skip_protobuf_field(buf, pos, wire)
    return tuple(dims)


def _parse_bundle_header(buf: bytes) -> int:
    num_shards = 1
    pos = 0
    while pos < len(buf):
        tag, pos = _read_varint(buf, pos)
        field, wire = tag >> 3, tag & 7
        if field == 1 and wire == 0:
            num_shards, pos = _read_varint(buf, pos)
        else:
            pos = _skip_protobuf_field(buf, pos, wire)
    return num_shards


def _parse_bundle_entry(buf: bytes) -> tuple[int, tuple[int, ...], int, int, int]:
    dtype = 0
    shape: tuple[int, ...] = ()
    shard_id = 0
    offset = 0
    size = 0
    pos = 0
    while pos < len(buf):
        tag, pos = _read_varint(buf, pos)
        field, wire = tag >> 3, tag & 7
        if field == 1 and wire == 0:
            dtype, pos = _read_varint(buf, pos)
        elif field == 2 and wire == 2:
            sub_len, pos = _read_varint(buf, pos)
            if sub_len < 0 or pos + sub_len > len(buf):
                raise ValueError("Truncated BundleEntryProto shape message")
            shape = _parse_tensor_shape(buf[pos:pos + sub_len])
            pos += sub_len
        elif field == 3 and wire == 0:
            shard_id, pos = _read_varint(buf, pos)
        elif field == 4 and wire == 0:
            offset, pos = _read_varint(buf, pos)
        elif field == 5 and wire == 0:
            size, pos = _read_varint(buf, pos)
        else:
            pos = _skip_protobuf_field(buf, pos, wire)
    return dtype, shape, shard_id, offset, size


def load_tf_checkpoint(prefix, keys=None) -> dict[str, np.ndarray]:
    """Load tensors from a TensorFlow v2 checkpoint without TensorFlow.

    Parameters
    ----------
    prefix : str or os.PathLike
        Checkpoint prefix such that ``<prefix>.index`` and
        ``<prefix>.data-00000-of-NNNNN`` exist (for directory-style prefixes
        like ``.../cnn_model_331_3_7/``, pass ``.../cnn_model_331_3_7/`` or
        the directory path with trailing slash; both ``<dir>/.index`` and
        ``<prefix>.index`` are handled).
    keys : iterable of str or callable, optional
        Optional subset of tensor names (or predicate ``fn(name) -> bool``) to
        materialize. Omitting it loads every supported tensor in the index.

    Returns
    -------
    dict[str, np.ndarray]
        Mapping from checkpoint tensor name to NumPy array.
    """
    prefix_str = str(prefix)
    index_path = Path(prefix_str + ".index")
    if not index_path.is_file() and Path(prefix_str).is_dir():
        prefix_str = str(Path(prefix_str)) + "/"
        index_path = Path(prefix_str + ".index")
    if not index_path.is_file():
        raise FileNotFoundError(
            "TensorFlow checkpoint index not found: %s" % index_path)

    if keys is None:
        want = None
    elif callable(keys):
        want = keys
    else:
        wanted_set = frozenset(keys)
        want = wanted_set.__contains__

    raw_index = index_path.read_bytes()
    num_shards = 1
    entries: dict[str, tuple[int, tuple[int, ...], int, int, int]] = {}
    for raw_key, raw_val in _iter_sstable(raw_index):
        if raw_key == b"":
            num_shards = _parse_bundle_header(raw_val)
            continue
        name = raw_key.decode("utf-8", errors="strict")
        if want is not None and not want(name):
            continue
        entries[name] = _parse_bundle_entry(raw_val)

    shards: dict[int, bytes] = {}
    tensors: dict[str, np.ndarray] = {}
    for name, (dtype_code, shape, shard_id, offset, size) in entries.items():
        np_dtype = _TF_DTYPES.get(dtype_code)
        if np_dtype is None:
            if want is not None:
                raise ValueError(
                    "Unsupported TensorFlow dtype %d for tensor %r"
                    % (dtype_code, name))
            continue
        if shard_id not in shards:
            shard_path = Path(
                "%s.data-%05d-of-%05d" % (prefix_str, shard_id, num_shards))
            if not shard_path.is_file():
                raise FileNotFoundError(
                    "TensorFlow checkpoint data shard not found: %s"
                    % shard_path)
            shards[shard_id] = shard_path.read_bytes()
        shard_bytes = shards[shard_id]
        expected_elements = 1
        for dim in shape:
            expected_elements *= dim
        expected_bytes = expected_elements * np_dtype.itemsize
        if size != expected_bytes:
            raise ValueError(
                "Tensor %r byte size %d != expected %d for shape %s and dtype %s"
                % (name, size, expected_bytes, shape, np_dtype))
        if offset < 0 or offset + size > len(shard_bytes):
            raise ValueError(
                "Tensor %r slice [%d:%d] out of bounds for %d-byte shard"
                % (name, offset, offset + size, len(shard_bytes)))
        arr = np.frombuffer(
            shard_bytes, dtype=np_dtype, count=expected_elements, offset=offset)
        tensors[name] = arr.reshape(shape).copy()

    return tensors
