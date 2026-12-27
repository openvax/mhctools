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

"""Lightweight standard-library FASTA readers and writers."""

from contextlib import nullcontext
import gzip
import os
import re


def _open_text_read(source):
    if isinstance(source, (str, os.PathLike)):
        path = os.fspath(source)
        if path.lower().endswith((".gz", ".gzip")):
            return gzip.open(path, "rt", encoding="utf-8")
        return open(path, encoding="utf-8")
    return nullcontext(source)


def _open_text_write(target):
    if isinstance(target, (str, os.PathLike)):
        return open(os.fspath(target), "w", encoding="utf-8")
    return nullcontext(target)


def read_fasta_records(source, *, reject_pre_header=False):
    """Yield ``(header, sequence)`` pairs from a FASTA path or text stream.

    Blank lines and semicolon-prefixed comment lines are ignored. Full header
    text after ``>`` is preserved and wrapped sequence lines are concatenated.
    Supports plain text and ``.gz``/``.gzip`` files when given a path.
    """
    header = None
    sequence_lines = []
    with _open_text_read(source) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence_lines)
                header = line[1:]
                sequence_lines = []
            elif header is None:
                if reject_pre_header:
                    raise ValueError(
                        "Sequence data appears before the first FASTA header")
            else:
                sequence_lines.append(line)
    if header is not None:
        yield header, "".join(sequence_lines)


def write_fasta_records(target, records):
    """Write ``(header, sequence)`` pairs to a FASTA path or text stream."""
    with _open_text_write(target) as handle:
        for header, sequence in records:
            if not isinstance(header, str):
                raise TypeError("FASTA headers must be strings")
            if not isinstance(sequence, str):
                raise TypeError("FASTA sequences must be strings")
            clean_header = header.replace("\r", "").replace("\n", "").strip()
            handle.write(">%s\n%s\n" % (clean_header, sequence))


def parse_fasta_dictionary(fasta_path):
    """Read prediction inputs, rejecting incomplete or conflicting records.

    Use the first whitespace-delimited token. Keep pipe-delimited identifiers
    intact except for GENCODE headers, which start with an Ensembl ID.
    """
    records = {}
    headers = {}
    for header, sequence in read_fasta_records(fasta_path, reject_pre_header=True):
        if not header or header[0].isspace():
            raise ValueError(f"No identifier on FASTA line >{header}")
        identifier = header.split(maxsplit=1)[0]
        if re.match(r"ENS[A-Z]*[GTP][0-9]+(?:[.][0-9]+)?[|]", identifier):
            identifier = identifier.partition("|")[0]
        if identifier in records:
            raise ValueError(
                f"Duplicate FASTA identifier {identifier!r} in "
                f">{headers[identifier]} and >{header}")
        if not sequence:
            raise ValueError(f"No sequence data for FASTA record >{header}")
        records[identifier] = sequence
        headers[identifier] = header
    return records
