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

import subprocess
import sys

import pytest

from mhctools import BindingPrediction, BindingPredictionCollection
from .common import eq_


def _sample_predictions():
    return [
        BindingPrediction(
            peptide="SIINFEKL",
            allele="HLA-A*02:01",
            affinity=1.5,
            percentile_rank=0.1,
            source_sequence_name="seq1",
            offset=0,
        ),
        BindingPrediction(
            peptide="ELAGIGILTV",
            allele="HLA-A*02:01",
            affinity=250.0,
            percentile_rank=1.2,
            source_sequence_name="seq1",
            offset=5,
        ),
        BindingPrediction(
            peptide="SIINFEKL",
            allele="HLA-B*07:02",
            affinity=4000.0,
            percentile_rank=15.0,
            source_sequence_name="seq2",
            offset=0,
        ),
    ]


def test_collection_to_dataframe():
    bp = BindingPrediction(
        peptide="SIINFEKL",
        allele="A0201",
        affinity=1.5,
        percentile_rank=0.1)
    collection = BindingPredictionCollection([bp])
    df = collection.to_dataframe()
    eq_(df.peptide.iloc[0], "SIINFEKL")
    eq_(df.affinity.iloc[0], 1.5)
    eq_(df.allele.iloc[0], "A0201")
    eq_(df.percentile_rank.iloc[0], 0.1)


def test_collection_sequence_filtering_grouping_and_sources(tmp_path):
    bps = _sample_predictions()
    collection = BindingPredictionCollection(
        [bps[1], bps[0], bps[0], bps[2]],
        distinct=True,
        sort_key=lambda bp: bp.affinity,
        sources=tmp_path / "preds.tsv",
    )
    assert len(collection) == 3
    assert collection[0] == bps[0]
    assert collection[-1] == bps[2]
    assert collection[:2] == [bps[0], bps[1]]
    assert collection.source == str(tmp_path / "preds.tsv")
    assert collection.path == str(tmp_path / "preds.tsv")
    assert collection.filename == "preds.tsv"
    assert collection.filenames == ["preds.tsv"]
    assert "with 3 elements" in collection.short_string()
    assert "... and 2 more" in collection.to_string(limit=1)

    strong = collection.filter(lambda bp: bp.affinity < 500)
    assert isinstance(strong, BindingPredictionCollection)
    assert list(strong) == [bps[0], bps[1]]
    assert strong.sources == collection.sources

    by_allele = collection.groupby(lambda bp: bp.allele)
    assert set(by_allele) == {"HLA-A*02:01", "HLA-B*07:02"}
    assert list(by_allele["HLA-A*02:01"]) == [bps[0], bps[1]]
    assert list(by_allele["HLA-B*07:02"]) == [bps[2]]

    by_multi = collection.multi_groupby(lambda bp: (bp.peptide, bp.allele))
    assert len(by_multi["SIINFEKL"]) == 2
    assert len(by_multi["HLA-B*07:02"]) == 1

    above = collection.filter_above_threshold(
        lambda bp: bp.peptide,
        {"SIINFEKL": 10.0, "ELAGIGILTV": 0.5},
        threshold=1.0,
    )
    assert [bp.peptide for bp in above] == ["SIINFEKL", "SIINFEKL"]

    csv_path = tmp_path / "out.csv"
    collection.to_csv(csv_path)
    assert "SIINFEKL" in csv_path.read_text()


def test_collection_serialization_and_equality():
    bps = _sample_predictions()
    collection = BindingPredictionCollection(bps, sources="run1")
    rebuilt_from_dict = BindingPredictionCollection.from_dict(collection.to_dict())
    rebuilt_from_json = BindingPredictionCollection.from_json(collection.to_json())
    assert rebuilt_from_dict == collection
    assert rebuilt_from_json == collection
    assert hash(rebuilt_from_json) == hash(collection)

    with pytest.raises(ValueError, match="sort_key"):
        BindingPredictionCollection(bps, sort_key=lambda bp: bp.affinity).to_json()


def test_collection_does_not_import_sercol():
    code = (
        "import sys\n"
        "from mhctools import BindingPrediction, BindingPredictionCollection\n"
        "bp = BindingPrediction(peptide='SIINFEKL', allele='HLA-A*02:01', affinity=1.5)\n"
        "c = BindingPredictionCollection([bp])\n"
        "assert len(c) == 1\n"
        "assert 'sercol' not in sys.modules, list(sys.modules)\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr or proc.stdout
