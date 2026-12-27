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

"""Unit tests for the TCR input type (no NetTCR install required)."""

import json

import pandas as pd
import pytest

from mhctools import TCR


def _tcr():
    return TCR(
        cdr1a="NSAFQY", cdr2a="TYSSGN", cdr3a="AMSGDGGSQGNLI",
        cdr1b="LNHDA", cdr2b="SQIVND", cdr3b="ASSIRAAYEQY",
        name="clone1")


def test_short_aliases_map_to_cdrs():
    t = _tcr()
    assert t.a1 == t.cdr1a
    assert t.a2 == t.cdr2a
    assert t.a3 == t.cdr3a
    assert t.b1 == t.cdr1b
    assert t.b2 == t.cdr2b
    assert t.b3 == t.cdr3b


def test_cdr_dict_keys_and_values():
    t = _tcr()
    assert t.cdr_dict() == {
        "a1": "NSAFQY", "a2": "TYSSGN", "a3": "AMSGDGGSQGNLI",
        "b1": "LNHDA", "b2": "SQIVND", "b3": "ASSIRAAYEQY"}


def test_gene_fields_and_upstream_style_deserialization():
    t = TCR.from_dict({
        "cdr3_TRA": "CAVR",
        "cdr3_TRB": "CASS",
        "TRAV": "TRAV12-2",
        "TRAJ": "TRAJ45",
        "TRBV": "TRBV2",
        "TRBJ": "TRBJ2-5",
    })
    assert t.cdr3a == "CAVR"
    assert t.cdr3b == "CASS"
    assert t.gene_dict() == {
        "TRAV": "TRAV12-2",
        "TRAJ": "TRAJ45",
        "TRBV": "TRBV2",
        "TRBJ": "TRBJ2-5",
    }


def test_gene_fields_do_not_break_original_positional_name_argument():
    t = TCR("a1", "a2", "a3", "b1", "b2", "b3", "clone")
    assert t.name == "clone"
    assert t.trav == ""


def test_identifier_uses_name_when_present():
    assert _tcr().identifier == "clone1"


def test_identifier_falls_back_to_cdr3_pair():
    t = TCR(cdr3a="AAA", cdr3b="BBB")
    assert t.identifier == "AAA/BBB"


def test_frozen():
    t = _tcr()
    with pytest.raises(AttributeError):
        t.cdr3b = "X"


def test_to_dict_round_trip():
    t = _tcr()
    t2 = TCR.from_dict(t.to_dict())
    assert t == t2


def test_to_dict_json_serializable():
    t = _tcr()
    t2 = TCR.from_dict(json.loads(json.dumps(t.to_dict())))
    assert t == t2


def test_from_dict_ignores_unknown_keys():
    t = TCR.from_dict({"cdr3b": "ASSF", "bogus": 1})
    assert t.cdr3b == "ASSF"


def test_from_dict_accepts_short_aliases_case_insensitive():
    t = TCR.from_dict({
        "A1": "NSAFQY",
        "a2": "TYSSGN",
        "A3": "AMSGDGGSQGNLI",
        "b1": "LNHDA",
        "B2": "SQIVND",
        "b3": "ASSIRAAYEQY",
    })
    assert t.cdr1a == "NSAFQY"
    assert t.cdr2a == "TYSSGN"
    assert t.cdr3a == "AMSGDGGSQGNLI"
    assert t.cdr1b == "LNHDA"
    assert t.cdr2b == "SQIVND"
    assert t.cdr3b == "ASSIRAAYEQY"


def test_from_dict_canonical_keys_win_over_aliases():
    t = TCR.from_dict({"A1": "ALIAS", "cdr1a": "CANONICAL"})
    assert t.cdr1a == "CANONICAL"


def test_from_series_accepts_aliases():
    row = pd.Series({"A3": "CAVR", "B3": "CASS", "name": "clone1"})
    t = TCR.from_series(row)
    assert t.cdr3a == "CAVR"
    assert t.cdr3b == "CASS"
    assert t.identifier == "clone1"


def test_tcr_from_series_and_dict_coerce_missing_values_to_empty_string():
    row1 = pd.Series({"A3": float("nan"), "B3": "CASS", "name": None, "TRAV": pd.NA})
    row2 = pd.Series({"A3": None, "B3": "CASS", "name": float("nan"), "TRAV": ""})
    t1 = TCR.from_series(row1)
    t2 = TCR.from_series(row2)
    assert t1 == t2
    assert len({t1, t2}) == 1
    assert t1.cdr3a == ""
    assert t1.name == ""
    assert t1.trav == ""
    assert isinstance(t1.identifier, str)
    assert t1.identifier == "/CASS"

    t3 = TCR.from_dict({"cdr3a": float("nan"), "cdr3b": "CASS", "name": float("nan")})
    assert t3 == t1
    with pytest.raises(TypeError):
        TCR.from_dict({"cdr3b": 123})
