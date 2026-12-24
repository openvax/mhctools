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

"""Command-line argument parsing helpers for numeric lists and ranges."""

def parse_int_list(string):
    """
    Parses a string of numbers and ranges into a list of integers. Ranges
    are separated by dashes and inclusive of both the start and end number.

    Example:
        parse_int_list("8 9 10,11-13") == [8,9,10,11,12,13]
    """
    integers = []
    for part in string.split(","):
        if not part.strip():
            raise ValueError("Expected a nonempty list of peptide lengths")
        for token in part.split():
            left, dash, right = token.partition("-")
            start = int(left)
            stop = int(right) if dash else start
            if start <= 0 or stop < start:
                raise ValueError(f"Expected a positive length or ascending range, got {token!r}")
            integers.extend(range(start, stop + 1))
    if len(set(integers)) != len(integers):
        raise ValueError("Repeated peptide lengths or overlapping ranges")
    return integers
