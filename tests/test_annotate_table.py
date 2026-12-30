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

"""Binary-free tests for mhctools.annotate.annotate_table.

Uses a deterministic in-memory predictor so best-allele selection and
direction handling can be asserted exactly (RandomBindingPredictor returns
fresh random scores on each call, so it can only be used for a structural
smoke test).
"""

import bz2
import csv
import gzip
import math

import pandas as pd
import pytest

from mhctools import (
    annotate_table,
    AnnotationSpec,
    RandomBindingPredictor,
)
from mhctools.annotate import (
    parse_annotation_spec,
    parse_annotation_specs,
    output_field_tokens,
)
from mhctools.annotation_fields import (
    OUTPUT_FIELDS,
    PREDICTOR_DEFAULT_FIELDS,
    default_fields_for_predictor,
)
from mhctools.cli.annotate_table import _write_predictor_info, main as cli_main
from mhctools.pred import Kind, MeasurementContext, PeptideResult, Prediction


# A fixed (peptide, allele) -> (affinity nM, score, percentile_rank) table.
# Chosen so the best allele differs by field, to catch direction bugs:
#   SIINFEKL: A*02:01 has lower IC50 (better affinity) but LOWER score;
#             B*07:02 has higher IC50 but HIGHER score.
_FIXTURE = {
    ("SIINFEKL", "HLA-A*02:01"): (100.0, 0.20, 5.0),
    ("SIINFEKL", "HLA-B*07:02"): (500.0, 0.90, 1.0),
    ("GILGFVFTL", "HLA-A*02:01"): (50.0, 0.80, 0.5),
    ("GILGFVFTL", "HLA-B*07:02"): (9000.0, 0.05, 40.0),
}


class _FixturePredictor:
    """Deterministic predictor returning predictions from ``_FIXTURE``.

    Only implements the ``predict`` method that ``annotate_table`` calls.
    Emits pMHC_affinity predictions carrying value (IC50), score, and rank.
    """

    def __init__(self, alleles):
        self.alleles = list(alleles) if alleles else []

    def predict(self, peptides):
        results = []
        for peptide in peptides:
            preds = []
            for allele in self.alleles:
                key = (peptide, allele)
                if key not in _FIXTURE:
                    continue
                affinity, score, rank = _FIXTURE[key]
                preds.append(Prediction(
                    kind=Kind.pMHC_affinity,
                    peptide=peptide,
                    allele=allele,
                    score=score,
                    value=affinity,
                    percentile_rank=rank,
                    predictor_name="fixture"))
            results.append(PeptideResult(preds=tuple(preds)))
        return results


def _factory(alleles):
    return _FixturePredictor(alleles)


# A fixed peptide -> processing score table for the allele-free path.
_PROCESSING = {"SIINFEKL": 0.80, "GILGFVFTL": 0.30}


class _ProcessingFixturePredictor:
    """Deterministic allele-free predictor (like a processing predictor).

    Emits antigen_processing predictions with no allele, so annotate_table
    routes them through the by-peptide lookup rather than the (peptide,
    allele) lookup.
    """

    def __init__(self, alleles=None):
        pass

    def predict(self, peptides):
        results = []
        for peptide in peptides:
            preds = []
            if peptide in _PROCESSING:
                preds.append(Prediction(
                    kind=Kind.antigen_processing,
                    peptide=peptide,
                    allele="",
                    score=_PROCESSING[peptide],
                    predictor_name="processing-fixture"))
            results.append(PeptideResult(preds=tuple(preds)))
        return results


class _HalfLifeFixturePredictor:
    def predict(self, peptides):
        return [PeptideResult(preds=tuple(
            Prediction(
                kind=Kind.peptide_half_life,
                peptide=peptide,
                score=value,
                value=value,
                measurement_context=MeasurementContext(
                    estimate_type="ml_predicted",
                    analyte="parent peptide",
                    matrix=matrix,
                    unit="hours",
                    transform="linear"))
            for matrix, value in (("human serum", 2.0),
                                  ("whole blood", 5.0))))
            for peptide in peptides]


def _table():
    return pd.DataFrame({
        "sample_id": ["s1", "s2"],
        "hit": [1, 0],
        "peptide": ["SIINFEKL", "GILGFVFTL"],
        "hla": ["HLA-A*02:01 HLA-B*07:02", "A0201,B0702"],
    })


class _EchoPredictor:
    """Record inputs and score every peptide/allele pair it receives."""

    def __init__(self, alleles):
        self.alleles = list(alleles or [])
        self.calls = []

    def predict(self, peptides):
        self.calls.append(list(peptides))
        return [PeptideResult(preds=tuple(
            Prediction(
                kind=Kind.pMHC_affinity,
                peptide=peptide,
                allele=allele,
                score=0.5,
                value=100.0,
                predictor_name="echo")
            for allele in self.alleles)) for peptide in peptides]


def test_affinity_picks_lowest_ic50():
    out = annotate_table(
        _table(),
        [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    row = out[out.peptide == "SIINFEKL"].iloc[0]
    # A*02:01 has the lower IC50 (100 < 500) -> better affinity
    assert row["aff"] == 100.0
    assert row["aff_best_allele"] == "HLA-A*02:01"
    row2 = out[out.peptide == "GILGFVFTL"].iloc[0]
    assert row2["aff"] == 50.0
    assert row2["aff_best_allele"] == "HLA-A*02:01"


def test_score_picks_highest_and_differs_from_affinity():
    out = annotate_table(
        _table(),
        [AnnotationSpec(_factory, "sc", field="score")],
        allele_column="hla")
    row = out[out.peptide == "SIINFEKL"].iloc[0]
    # B*07:02 has the higher score (0.90 > 0.20) even though worse affinity
    assert row["sc"] == 0.90
    assert row["sc_best_allele"] == "HLA-B*07:02"


def test_percentile_rank_picks_lowest():
    out = annotate_table(
        _table(),
        [AnnotationSpec(_factory, "pr", field="percentile_rank")],
        allele_column="hla")
    row = out[out.peptide == "SIINFEKL"].iloc[0]
    # B*07:02 has the lower rank (1.0 < 5.0) -> better
    assert row["pr"] == 1.0
    assert row["pr_best_allele"] == "HLA-B*07:02"


def test_preserves_input_columns_and_order():
    df = _table()
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    # original columns come first, unchanged, then the two appended columns
    assert list(out.columns) == list(df.columns) + ["aff", "aff_best_allele"]
    pd.testing.assert_frame_equal(out[df.columns], df)


def test_does_not_mutate_input():
    df = _table()
    before = df.copy()
    annotate_table(df, [AnnotationSpec(_factory, "aff")], allele_column="hla")
    pd.testing.assert_frame_equal(df, before)


def test_multiple_specs_appended_independently():
    out = annotate_table(
        _table(),
        [AnnotationSpec(_factory, "aff", field="affinity"),
         AnnotationSpec(_factory, "sc", field="score", add_best_allele=False)],
        allele_column="hla")
    assert "aff" in out.columns and "aff_best_allele" in out.columns
    assert "sc" in out.columns
    # add_best_allele=False suppresses the provenance column
    assert "sc_best_allele" not in out.columns


def test_half_life_aliases_select_the_context_not_a_separate_kind():
    table = pd.DataFrame({"peptide": ["SIINFEKL"]})
    out = annotate_table(table, [
        AnnotationSpec(
            _HalfLifeFixturePredictor(), "serum", field="serum_half_life"),
        AnnotationSpec(
            _HalfLifeFixturePredictor(), "blood", field="blood_half_life"),
    ])

    assert out.iloc[0]["serum"] == 2.0
    assert out.iloc[0]["blood"] == 5.0


def test_generic_half_life_annotation_rejects_mixed_contexts():
    table = pd.DataFrame({"peptide": ["SIINFEKL"]})
    with pytest.raises(ValueError, match="multiple measurement contexts"):
        annotate_table(table, [AnnotationSpec(
            _HalfLifeFixturePredictor(),
            "half_life",
            field="peptide_half_life")])


def test_missing_allele_yields_nan():
    # Populate the lookup for the same peptide and a supported allele. An
    # unsupported allele must not inherit that other allele's prediction.
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "SIINFEKL"],
        "hla": ["HLA-A*02:01", "HLA-C*07:01"],
    })
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    assert out.iloc[0]["aff"] == 100.0
    assert out.iloc[0]["aff_best_allele"] == "HLA-A*02:01"
    assert math.isnan(out.iloc[1]["aff"])
    assert out.iloc[1]["aff_best_allele"] is None


def test_best_allele_provenance_preserves_duplicate_nondefault_index():
    table = pd.DataFrame({
        "peptide": ["SIINFEKL", "SIINFEKL"],
        "hla": ["HLA-A*02:01", None],
    }, index=[17, 17])
    out = annotate_table(table, [AnnotationSpec(_factory, "aff")], allele_column="hla")
    assert list(out.index) == [17, 17]
    assert out["aff_best_allele"].dtype == object
    assert out.iloc[0]["aff_best_allele"] == "HLA-A*02:01"
    assert out.iloc[1]["aff_best_allele"] is None


def test_unknown_peptide_yields_nan():
    df = pd.DataFrame({
        "peptide": ["WWWWWWWWW"],  # not in the fixture
        "hla": ["HLA-A*02:01"],
    })
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    assert math.isnan(out.iloc[0]["aff"])


def test_empty_allele_cell_yields_nan():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "GILGFVFTL"],
        "hla": ["HLA-A*02:01", None],
    })
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    assert out.iloc[0]["aff"] == 100.0
    assert math.isnan(out.iloc[1]["aff"])
    assert out.iloc[1]["aff_best_allele"] is None


@pytest.mark.parametrize("missing", [float("nan"), pd.NA, None, "   "])
def test_missing_peptide_cell_is_not_sent_to_predictor(missing):
    predictor = _EchoPredictor(["HLA-A*02:01"])
    df = pd.DataFrame({
        "peptide": [missing, "SIINFEKL"],
        "hla": ["HLA-A*02:01", "HLA-A*02:01"],
    })
    out = annotate_table(
        df, [AnnotationSpec(predictor, "aff", field="affinity")],
        allele_column="hla")
    assert predictor.calls == [["SIINFEKL"]]
    assert math.isnan(out.iloc[0]["aff"])
    assert out.iloc[0]["aff_best_allele"] is None
    assert out.iloc[1]["aff"] == 100.0


def test_pandas_missing_allele_is_not_passed_to_factory():
    built_with = []

    def factory(alleles):
        built_with.append(alleles)
        return _EchoPredictor(alleles)

    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "GILGFVFTL"],
        "hla": pd.Series([pd.NA, "HLA-A*02:01"], dtype="string"),
    })
    out = annotate_table(
        df, [AnnotationSpec(factory, "aff", field="affinity")],
        allele_column="hla")
    assert built_with == [["HLA-A*02:01"]]
    assert math.isnan(out.iloc[0]["aff"])
    assert out.iloc[0]["aff_best_allele"] is None
    assert out.iloc[1]["aff"] == 100.0


def test_column_collision_raises():
    df = _table()
    df["aff"] = 0.0
    with pytest.raises(ValueError, match="already exists"):
        annotate_table(
            df, [AnnotationSpec(_factory, "aff", field="affinity")],
            allele_column="hla")


def test_column_collision_overwrite_allowed():
    df = _table()
    df["aff"] = 0.0
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla", overwrite=True)
    assert out.iloc[0]["aff"] == 100.0


def test_missing_peptide_column_raises():
    with pytest.raises(KeyError, match="peptide"):
        annotate_table(
            pd.DataFrame({"seq": ["SIINFEKL"]}),
            [AnnotationSpec(_factory, "aff")])


def test_missing_allele_column_raises():
    with pytest.raises(KeyError, match="nope"):
        annotate_table(
            _table(), [AnnotationSpec(_factory, "aff")],
            allele_column="nope")


def test_non_dataframe_raises():
    with pytest.raises(TypeError, match="DataFrame"):
        annotate_table("not a df", [AnnotationSpec(_factory, "aff")])


def test_custom_best_allele_column_name():
    out = annotate_table(
        _table(),
        [AnnotationSpec(_factory, "aff", field="affinity",
                        best_allele_column="winner")],
        allele_column="hla")
    assert "winner" in out.columns
    assert "aff_best_allele" not in out.columns


def test_prebuilt_predictor_instance_used_directly():
    # Passing a built predictor (not a factory) should work: it is used as-is.
    predictor = _FixturePredictor(["HLA-A*02:01", "HLA-B*07:02"])
    out = annotate_table(
        _table(), [AnnotationSpec(predictor, "aff", field="affinity")],
        allele_column="hla")
    assert out[out.peptide == "SIINFEKL"].iloc[0]["aff"] == 100.0


# --- duplicate output-column guard (cross-spec) -----------------------------

def test_duplicate_output_column_across_specs_raises():
    with pytest.raises(ValueError, match="more than one spec"):
        annotate_table(
            _table(),
            [AnnotationSpec(_factory, "dup", field="affinity"),
             AnnotationSpec(_factory, "dup", field="score")],
            allele_column="hla")


def test_duplicate_output_column_across_specs_raises_even_with_overwrite():
    # overwrite lets you replace an *existing* column, but two specs writing
    # the same new column would still clobber each other -> always an error.
    with pytest.raises(ValueError, match="more than one spec"):
        annotate_table(
            _table(),
            [AnnotationSpec(_factory, "dup", field="affinity"),
             AnnotationSpec(_factory, "dup", field="score")],
            allele_column="hla", overwrite=True)


def test_duplicate_best_allele_column_across_specs_raises():
    # distinct score columns, but the same explicit provenance column
    with pytest.raises(ValueError, match="more than one spec"):
        annotate_table(
            _table(),
            [AnnotationSpec(_factory, "a", field="affinity",
                            best_allele_column="prov"),
             AnnotationSpec(_factory, "b", field="score",
                            best_allele_column="prov")],
            allele_column="hla")


def test_output_column_collides_with_other_spec_best_allele_raises():
    # spec A's score column name equals spec B's provenance column name
    with pytest.raises(ValueError, match="more than one spec"):
        annotate_table(
            _table(),
            [AnnotationSpec(_factory, "b_best_allele", field="affinity"),
             AnnotationSpec(_factory, "b", field="score")],
            allele_column="hla")


# --- peptide normalization (case / whitespace insensitive matching) ---------

def test_peptide_matched_case_insensitively():
    df = pd.DataFrame({"peptide": ["siinfekl"], "hla": ["HLA-A*02:01"]})
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    # matched the fixture (keyed uppercase) despite the lowercase cell
    assert out.iloc[0]["aff"] == 100.0
    # the input peptide column is preserved verbatim, not uppercased
    assert out.iloc[0]["peptide"] == "siinfekl"


def test_peptide_matched_ignoring_surrounding_whitespace():
    df = pd.DataFrame({"peptide": [" SIINFEKL "], "hla": ["HLA-A*02:01"]})
    out = annotate_table(
        df, [AnnotationSpec(_factory, "aff", field="affinity")],
        allele_column="hla")
    assert out.iloc[0]["aff"] == 100.0
    assert out.iloc[0]["peptide"] == " SIINFEKL "


# --- allele-free predictor path (by-peptide lookup) -------------------------

def test_processing_field_token_pins_antigen_processing_kind():
    # the 'processing' field selects Kind.antigen_processing (higher-better)
    spec = AnnotationSpec(_factory, "col", field="processing")
    assert spec.kind == Kind.antigen_processing
    assert spec.prediction_field == "score"
    df = pd.DataFrame({"peptide": ["SIINFEKL", "GILGFVFTL", "WWWWWWWWW"]})
    out = annotate_table(
        df,
        [AnnotationSpec(lambda alleles: _ProcessingFixturePredictor(),
                        "proc", field="processing")])
    assert out.iloc[0]["proc"] == 0.80
    assert out.iloc[1]["proc"] == 0.30
    assert math.isnan(out.iloc[2]["proc"])


def test_allele_free_predictor_uses_by_peptide_lookup():
    df = pd.DataFrame({"peptide": ["SIINFEKL", "GILGFVFTL", "WWWWWWWWW"]})
    out = annotate_table(
        df,
        [AnnotationSpec(lambda alleles: _ProcessingFixturePredictor(),
                        "proc", field="score")])
    # no allele column -> no provenance column
    assert "proc" in out.columns
    assert "proc_best_allele" not in out.columns
    assert out.iloc[0]["proc"] == 0.80
    assert out.iloc[1]["proc"] == 0.30
    # peptide absent from the fixture -> NaN
    assert math.isnan(out.iloc[2]["proc"])


def test_allele_free_predictor_works_even_with_allele_column_present():
    # An allele-free predictor emits allele-less predictions; when a (peptide,
    # allele) lookup finds nothing, we fall back to the by-peptide prediction,
    # so the score is still filled in rather than silently NaN.
    df = pd.DataFrame({"peptide": ["SIINFEKL"], "hla": ["HLA-A*02:01"]})
    out = annotate_table(
        df,
        [AnnotationSpec(lambda alleles: _ProcessingFixturePredictor(),
                        "proc", field="score")],
        allele_column="hla")
    assert out.iloc[0]["proc"] == 0.80
    # the winning prediction had no allele -> provenance is None
    assert out.iloc[0]["proc_best_allele"] is None


# --- spec parsing -----------------------------------------------------------

def test_parse_spec_full():
    spec = parse_annotation_spec("netmhcpan42-ba:mycol:affinity")
    assert spec.output_column == "mycol"
    assert spec.field == "affinity"
    assert spec.kind == Kind.pMHC_affinity
    assert spec.prediction_field == "value"
    assert spec.units == "nM"


def test_parse_spec_defaults_column_and_field():
    spec = parse_annotation_spec("mixmhcpred")
    assert spec.field == "presentation"
    assert spec.output_column == "mixmhcpred_presentation"

    calis = parse_annotation_spec("calis")
    assert calis.field == "immunogenicity"
    assert calis.output_column == "calis_immunogenicity"

    weirdo = parse_annotation_spec("weirdo")
    assert weirdo.field == "foreignness"
    assert weirdo.output_column == "weirdo_foreignness"

    cavaco = parse_annotation_spec("cavaco")
    assert cavaco.field == "peptide_half_life"
    assert cavaco.output_column == "cavaco_peptide_half_life"

    pepsickle = parse_annotation_spec("pepsickle")
    assert pepsickle.field == "proteasome_cleavage"
    assert pepsickle.output_column == "pepsickle_proteasome_cleavage"


def test_parse_spec_default_field_only():
    spec = parse_annotation_spec("netmhcpan42-el:elcol")
    assert spec.output_column == "elcol"
    assert spec.field == "presentation"

    spec_ba = parse_annotation_spec("netmhcpan42-ba:bacol")
    assert spec_ba.output_column == "bacol"
    assert spec_ba.field == "affinity"


def test_parse_specs_expands_multikind_predictor_and_shares_factory():
    specs = parse_annotation_specs("mhcflurry")
    assert [(s.output_column, s.field) for s in specs] == [
        ("mhcflurry_affinity", "affinity"),
        ("mhcflurry_presentation", "presentation"),
        ("mhcflurry_processing", "processing"),
    ]
    assert specs[0].predictor is specs[1].predictor is specs[2].predictor

    pan_specs = parse_annotation_specs("netmhcpan42")
    assert [(s.output_column, s.field) for s in pan_specs] == [
        ("netmhcpan42_affinity", "affinity"),
        ("netmhcpan42_presentation", "presentation"),
    ]
    assert pan_specs[0].predictor is pan_specs[1].predictor


def test_parse_spec_rejects_ambiguous_multikind_without_field():
    with pytest.raises(ValueError, match="multiple default outputs"):
        parse_annotation_spec("mhcflurry")
    with pytest.raises(ValueError, match="cannot map to single column"):
        parse_annotation_specs("mhcflurry:mycol")
    # Explicit field on a multi-kind predictor works cleanly.
    spec = parse_annotation_spec("mhcflurry:mycol:presentation")
    assert spec.output_column == "mycol"
    assert spec.field == "presentation"


def test_every_cli_predictor_has_valid_default_fields():
    import importlib.util
    from pathlib import Path
    from mhctools.cli.args import _PREDICTORS

    matrix_path = Path(__file__).resolve().parent.parent / "scripts" / "predictor_matrix.py"
    spec = importlib.util.spec_from_file_location("predictor_matrix", matrix_path)
    assert spec is not None and spec.loader is not None
    matrix = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(matrix)
    kinds_by_cli = {
        cli_name: set(row["kinds"])
        for row in matrix.ROWS
        for cli_name in row["cli"]
    }

    assert set(PREDICTOR_DEFAULT_FIELDS) == set(_PREDICTORS)
    for name in _PREDICTORS:
        fields = default_fields_for_predictor(name)
        assert len(fields) >= 1
        for field in fields:
            assert field in OUTPUT_FIELDS
            kind, _ = OUTPUT_FIELDS[field]
            if kind is not None:
                assert kind in kinds_by_cli[name], (
                    f"{name}: default field {field!r} -> kind {kind!r} "
                    f"not in predictor_matrix kinds {kinds_by_cli[name]!r}"
                )


def test_annotate_table_runs_shared_predictor_once_for_multiple_fields():
    calls = []

    class _CountingMultiKind(_MultiKindFixturePredictor):
        def predict(self, peptides):
            calls.append(list(peptides))
            return super().predict(peptides)

    def shared_factory(alleles):
        return _CountingMultiKind(alleles)

    out = annotate_table(
        _table(),
        [
            AnnotationSpec(shared_factory, "multi_affinity", field="affinity"),
            AnnotationSpec(shared_factory, "multi_presentation", field="presentation"),
        ],
        allele_column="hla",
    )
    assert len(calls) == 1
    assert list(out["multi_affinity"]) == [100.0, 100.0]
    assert list(out["multi_presentation"]) == [0.9, 0.9]


def test_predict_table_cli_bare_names_space_comma_and_repeated(tmp_path):
    source = tmp_path / "input.csv"
    source.write_text("peptide\nSIINFEKL\nGILGFVFTL\n")

    for idx, predictor_args in enumerate([
        ["--predictor", "calis", "cavaco"],
        ["--predictor", "calis,cavaco"],
        ["--predictor", "calis", "--predictor", "cavaco"],
    ]):
        out = tmp_path / f"out_{idx}.csv"
        info = tmp_path / f"info_{idx}.csv"
        cli_main([
            "--input", str(source),
            "--out", str(out),
            "--predictor-info", str(info),
            *predictor_args,
        ])
        df = pd.read_csv(out)
        assert list(df.columns) == [
            "peptide", "calis_immunogenicity", "cavaco_peptide_half_life"
        ]
        assert df["calis_immunogenicity"].notna().all()
        assert df["cavaco_peptide_half_life"].notna().all()

        info_df = pd.read_csv(info, keep_default_na=False)
        assert list(info_df["output_column"]) == [
            "calis_immunogenicity", "cavaco_peptide_half_life"
        ]
        assert list(info_df["score_field"]) == [
            "immunogenicity", "peptide_half_life"
        ]
        assert list(info_df["units"]) == ["", "hours"]
        assert list(info_df["higher_is_better"]) == ["True", ""]


def test_parse_spec_unknown_predictor():
    with pytest.raises(ValueError, match="Unknown predictor"):
        parse_annotation_spec("does-not-exist:c:affinity")


def test_parse_spec_unknown_field():
    with pytest.raises(ValueError, match="Unknown output field"):
        parse_annotation_spec("mixmhcpred:c:bogus")


def test_bad_field_in_spec_object_raises():
    with pytest.raises(ValueError, match="Unknown output field"):
        AnnotationSpec(_factory, "col", field="nonsense")


def test_output_field_tokens_include_primary_three():
    tokens = output_field_tokens()
    for expected in ("affinity", "score", "percentile_rank"):
        assert expected in tokens


# --- stability token reads `score` (NetMHCstabpan puts Thalf there) ---------

class _StabilityFixturePredictor:
    """Allele-bearing predictor emitting pMHC_stability with half-life in
    ``score`` and no ``value`` — mirroring parse_netmhcstabpan."""

    def __init__(self, alleles):
        self.alleles = list(alleles) if alleles else []

    def predict(self, peptides):
        results = []
        for peptide in peptides:
            preds = [
                Prediction(
                    kind=Kind.pMHC_stability,
                    peptide=peptide,
                    allele=allele,
                    score=12.5,          # half-life (hours), higher = better
                    value=None,          # NetMHCstabpan sets no ic50
                    predictor_name="stab-fixture")
                for allele in self.alleles]
            results.append(PeptideResult(preds=tuple(preds)))
        return results


def test_stability_token_reads_score_not_value():
    # Regression: the `stability` token used to map to `value`, which
    # NetMHCstabpan never populates, so the column was always NaN.
    spec = parse_annotation_spec("netmhcstabpan:stab:stability")
    assert (spec.kind, spec.prediction_field) == (Kind.pMHC_stability, "score")
    assert spec.units == "hours"

    out = annotate_table(
        _table(),
        [AnnotationSpec(lambda a: _StabilityFixturePredictor(a), "stab",
                        field="stability")],
        allele_column="hla")
    assert list(out["stab"]) == [12.5, 12.5]  # not NaN


def test_predictor_info_includes_units(tmp_path):
    path = tmp_path / "predictors.csv"
    specs = [
        AnnotationSpec(_factory, "aff", field="affinity"),
        AnnotationSpec(_factory, "score", field="score"),
        AnnotationSpec(_factory, "rank", field="percentile_rank"),
        AnnotationSpec(_factory, "stab", field="stability"),
    ]
    _write_predictor_info(path, ["a", "b", "c", "d"], specs)
    info = pd.read_csv(path, keep_default_na=False)
    assert list(info.columns) == [
        "predictor", "output_column", "score_field", "units",
        "higher_is_better"]
    assert list(info.units) == ["nM", "", "percentile", "hours"]


@pytest.mark.parametrize("rows, line, fields", [
    ("S1,S2,SIINFEKL,HLA-A*02:01\n", 2, 4),
    ("S1,SIINFEKL,HLA-A*02:01\nS2,SIINFEKL,HLA-A*02:01,\n", 3, 4),
    ("S1,SIINFEKL\n", 2, 2),
])
def test_predict_table_rejects_ragged_csv_before_writing(
        tmp_path, capsys, rows, line, fields):
    source, output, info = (tmp_path / name for name in ("in.csv", "out.csv", "info.csv"))
    source.write_text("sample,peptide,allele\n" + rows)
    output.write_text("previous output")
    info.write_text("previous info")
    with pytest.raises(SystemExit) as error:
        cli_main(["--input", str(source), "--out", str(output),
                  "--predictor-info", str(info), "--alleles-column", "allele",
                  "--predictor", "random:score:score"])
    assert error.value.code == 2
    assert f"Expected 3 fields in line {line}, saw {fields}" in capsys.readouterr().err
    assert output.read_text() == "previous output"
    assert info.read_text() == "previous info"


@pytest.mark.parametrize("suffix, opener", [("", open), (".gz", gzip.open), (".bz2", bz2.open)])
def test_predict_table_counts_logical_csv_fields(tmp_path, suffix, opener):
    path, out = tmp_path / ("input.csv" + suffix), tmp_path / "output.csv"
    with opener(path, "wt", encoding="utf-8-sig", newline="") as f:
        f.write('sample,peptide,allele,note\r\n\r\n"001,A",SIINFEKL,HLA-A*02:01,"x\r\ny"\r\n')
    cli_main(["--input", str(path), "--out", str(out), "--alleles-column", "allele",
              "--predictor", "random:score:score"])
    with out.open(newline="") as f:
        [row] = list(csv.DictReader(f))
    assert row["sample"] == "001,A"
    assert row["note"] == "x\r\ny"


@pytest.mark.parametrize("text", [
    "",
    "sample,sample,peptide\nS1,S2,SIINFEKL\n",
    'sample,peptide\n"unclosed,SIINFEKL\n',
])
def test_predict_table_invalid_csv_does_not_create_output(tmp_path, text):
    path, out = tmp_path / "input.csv", tmp_path / "output.csv"
    path.write_text(text)
    with pytest.raises(SystemExit) as error:
        cli_main(["--input", str(path), "--out", str(out), "--predictor", "random:score:score"])
    assert error.value.code == 2
    assert not out.exists()


def test_predict_table_preserves_csv_cells(tmp_path):
    source, output = tmp_path / "input.csv", tmp_path / "result.csv"
    source.write_text(
        "peptide,allele,sample,cohort,measurement\n"
        "SIINFEKL,HLA-A*02:01,001,NA,000.500\n"
        "SIINFEKL,HLA-A*02:01,1,UK,1e-09\n"
        "NaN,,null,,\n")
    cli_main(["--input", str(source), "--out", str(output),
              "--alleles-column", "allele", "--predictor", "random:score:score"])
    with source.open() as f, output.open() as g:
        rows = list(csv.DictReader(g))
        scores = [row.pop("score") for row in rows]
        assert [row.pop("score_best_allele") for row in rows] == ["HLA-A*02:01", "HLA-A*02:01", ""]
        assert rows == list(csv.DictReader(f))
    assert scores[0] and scores[1] and not scores[2]


@pytest.mark.parametrize("target", ["input", "output", "symlink", "hardlink", "new"])
def test_predictor_info_cannot_overwrite_tables(tmp_path, target, monkeypatch):
    source, output = tmp_path / "input.csv", tmp_path / "result.csv"
    source.write_text("peptide\nSIINFEKL\n")
    output.write_text("previous results\n")
    info = tmp_path / "info.csv"
    if target == "input":
        info = source
    elif target == "output":
        info = output
    elif target == "symlink":
        info.symlink_to(source)
    elif target == "hardlink":
        info.hardlink_to(output)
    else:
        output = tmp_path / "new.csv"
        info = tmp_path / ".." / tmp_path.name / "new.csv"
    monkeypatch.setattr("mhctools.annotate.annotate_table",
                        lambda *a, **kw: pytest.fail("predictor ran before path validation"))
    with pytest.raises(SystemExit) as error:
        cli_main(["--input", str(source), "--out", str(output), "--overwrite",
                  "--predictor-info", str(info), "--predictor", "random:score:score"])
    assert error.value.code == 2
    assert source.read_text() == "peptide\nSIINFEKL\n"
    assert (tmp_path / "result.csv").read_text() == "previous results\n"
    assert not (tmp_path / "new.csv").exists()


def test_predict_table_csv_rounds_predictions_but_not_input_floats(
        monkeypatch, tmp_path):
    input_path = tmp_path / "input.csv"
    output_path = tmp_path / "output.csv"
    input_path.write_text(
        "peptide,measurement\nSIINFEKL,0.123456789012345\n")
    monkeypatch.setattr(
        "mhctools.annotate.annotate_table",
        lambda table, *args, **kwargs: table.assign(
            score=[0.02069018702171587]))
    cli_main([
        "--input", str(input_path),
        "--out", str(output_path),
        "--predictor", "random:score:score",
    ])
    text = output_path.read_text()
    assert "0.123456789012345" in text
    assert "0.0206902" in text
    assert "0.02069018702171587" not in text


# --- generic score/rank token is rejected on multi-kind predictors ----------

class _MultiKindFixturePredictor:
    """Emits BOTH affinity and presentation for the same (peptide, allele)."""

    def __init__(self, alleles):
        self.alleles = list(alleles) if alleles else []

    def predict(self, peptides):
        results = []
        for peptide in peptides:
            preds = []
            for allele in self.alleles:
                preds.append(Prediction(
                    kind=Kind.pMHC_affinity, peptide=peptide, allele=allele,
                    score=0.2, value=100.0, predictor_name="multi"))
                preds.append(Prediction(
                    kind=Kind.pMHC_presentation, peptide=peptide, allele=allele,
                    score=0.9, predictor_name="multi"))
            results.append(PeptideResult(preds=tuple(preds)))
        return results


def test_generic_score_token_ambiguous_multikind_raises():
    with pytest.raises(ValueError, match="[Aa]mbiguous"):
        annotate_table(
            _table(),
            [AnnotationSpec(lambda a: _MultiKindFixturePredictor(a), "s",
                            field="score")],
            allele_column="hla")


def test_kind_specific_token_unambiguous_on_multikind():
    # The same multi-kind predictor is fine with a kind-specific token.
    out = annotate_table(
        _table(),
        [AnnotationSpec(lambda a: _MultiKindFixturePredictor(a), "pres",
                        field="presentation")],
        allele_column="hla")
    assert list(out["pres"]) == [0.9, 0.9]


# --- integration-flavored smoke test with the real random predictor ---------

def test_random_predictor_smoke():
    df = _table()
    out = annotate_table(
        df,
        [AnnotationSpec(lambda a: RandomBindingPredictor(alleles=a),
                        "rand", field="affinity")],
        allele_column="hla")
    assert list(out.columns) == list(df.columns) + ["rand", "rand_best_allele"]
    # every row got a numeric prediction and a best allele from its own set
    for _, row in out.iterrows():
        assert not math.isnan(row["rand"])
        assert row["rand_best_allele"] in {"HLA-A*02:01", "HLA-B*07:02"}


@pytest.mark.parametrize("allele", ["", "HLA-A*02:01"])
def test_duplicate_measurements_cannot_overwrite_by_result_order(allele):
    from dataclasses import replace
    from mhctools import Panel

    class Duplicate(RandomBindingPredictor):
        def predict(self, peptides):
            return [PeptideResult(preds=(first, replace(first, value=second))) for p in peptides]

    first = Prediction(kind=Kind.pMHC_affinity, peptide="SIINFEKL", allele=allele, value=7., score=.8)
    model = Duplicate()
    table = pd.DataFrame({"peptide": ["SIINFEKL"]})
    for run in (Panel([model]).annotate, lambda df: annotate_table(df, [model])):
        second = 11000.
        with pytest.raises(ValueError, match="Conflicting.*SIINFEKL"):
            run(table)
        second = 7.
        assert run(table).iloc[0, 1] == 7.


def test_optional_inputs_are_parsed_only_by_consumers_and_positions_are_exact():
    from mhctools import NeoAgGBM, Panel

    model = NeoAgGBM()
    df = pd.DataFrame({
        "peptide": ["MVMAYDHYV"] * 2,
        "reference_peptide": ["MVMAYDRYV"] * 2,
        "variant_position": ["7.0", ""], "abundance": ["unused", ""]})
    for run in (Panel([model]).annotate, lambda table: annotate_table(table, [model])):
        scores = run(df).iloc[:, -1]
        assert scores.notna().all() and scores.iloc[0] == scores.iloc[1]
        for invalid in (7.9, True, "7.0000000000000001", 6):
            with pytest.raises(ValueError, match="variant_position"):
                run(df.assign(variant_position=invalid))


def test_predict_table_ignores_unconsumed_context_without_changing_cells(tmp_path):
    source, output = tmp_path / "in.csv", tmp_path / "out.csv"
    source.write_text("peptide,variant_position,abundance\nSIINFEKL,,\nGILGFVFTL,ins,A\n")
    cli_main(["--input", str(source), "--out", str(output), "--predictor", "calis"])
    frame = pd.read_csv(output, dtype=str, keep_default_na=False)
    pd.testing.assert_frame_equal(frame.iloc[:, :3], pd.read_csv(source, dtype=str, keep_default_na=False))
    assert frame.iloc[:, -1].ne("").all()


def test_repeated_genotypes_normalized_once_per_cell_spelling(monkeypatch):
    from mhctools import Panel, annotate

    names = []
    original = annotate.normalize_allele_name_or_raw

    def count(name):
        names.append(name)
        return original(name)

    monkeypatch.setattr(annotate, "normalize_allele_name_or_raw", count)
    table = pd.DataFrame({"peptide": ["SIINFEKL"] * 4, "hla": ["A0201,B0702", None, "B0702", "A0201,B0702"]})
    model = RandomBindingPredictor(alleles=["A0201", "B0702"])
    for run in (Panel([model]).annotate, lambda df, **kw: annotate_table(df, [model], **kw)):
        names.clear()
        result = run(table, allele_column="hla")
        assert 0 < len(names) <= 3
        assert result.iloc[1, -1] is None
        assert result.iloc[2, -1] == "HLA-B*07:02"
        assert result.iloc[0, -1] == result.iloc[3, -1]


def test_predict_table_preserves_explicit_empty_record(tmp_path):
    path, out = tmp_path / "in.csv", tmp_path / "out.csv.gz"
    path.write_text('peptide\nSIINFEKLA\n\n""\n"   "\nGILGFVFTL\n')
    cli_main(["--input", str(path), "--out", str(out), "--predictor", "calis"])
    with gzip.open(out, "rt") as f:
        rows = list(csv.reader(f))
    assert [r[0] for r in rows] == ["peptide", "SIINFEKLA", "", "   ", "GILGFVFTL"]
    assert rows[2][1] == rows[3][1] == ""
    assert rows[1][1] and rows[4][1]


def test_predict_table_rejects_quoted_short_record(tmp_path, capsys):
    path, out = tmp_path / "in.csv", tmp_path / "out.csv"
    path.write_text('peptide,id\nSIINFEKLA,1\n""\nGILGFVFTL,3\n')
    with pytest.raises(SystemExit):
        cli_main(["--input", str(path), "--out", str(out), "--predictor", "calis"])
    assert "Expected 2 fields in line 3, saw 1" in capsys.readouterr().err
    assert not out.exists()


def test_predict_table_overwrite_only_applies_to_columns(tmp_path, capsys):
    path = tmp_path / "in.csv"
    path.write_text("peptide\nSIINFEKLA\n")
    with pytest.raises(SystemExit):
        cli_main(["--input", str(path), "--out", str(path), "--overwrite", "--predictor", "calis"])
    assert "different file from --input" in capsys.readouterr().err
    assert path.read_text() == "peptide\nSIINFEKLA\n"


@pytest.mark.parametrize("failure", ["write", "replace"])
@pytest.mark.parametrize("existing", [False, True])
def test_table_and_info_survive_publication_failure(tmp_path, monkeypatch, capsys, failure, existing):
    from pathlib import Path

    source, out, info = (tmp_path / name for name in ("in.csv", "out.csv", "info.csv"))
    source.write_text("peptide\nSIINFEKLA\n")
    if existing:
        out.write_text("old scores")
        info.write_text("old metadata")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    replace = Path.replace

    def fail_write(*args):
        raise OSError("metadata failure")

    def fail_replace(path, target):
        if target == info:
            raise OSError("metadata failure")
        return replace(path, target)

    if failure == "write":
        monkeypatch.setattr("mhctools.cli.annotate_table._write_predictor_info", fail_write)
    else:
        monkeypatch.setattr(Path, "replace", fail_replace)
    with pytest.raises(SystemExit):
        cli_main(["--input", str(source), "--out", str(out),
                  "--predictor-info", str(info), "--predictor", "calis"])
    captured = capsys.readouterr()
    assert "metadata failure" in captured.err
    assert "Wrote" not in captured.out
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_predict_table_cleans_missing_markers_in_flanks_and_preserves_canonical_aa(tmp_path):
    source, output = tmp_path / "in.csv", tmp_path / "out.csv"
    source.write_text(
        "peptide,n_flank,c_flank\n"
        "SIINFEKLA,NA,NaN\n"
        "SIINFEKLA,,\n"
        "SIINFEKLA,NAN,INF\n"
    )
    cli_main([
        "--input", str(source), "--out", str(output),
        "--predictor", "tap-smm:tap:tap_transport",
    ])
    with output.open() as handle:
        rows = list(csv.DictReader(handle))
    # Original CSV cells remain verbatim on export.
    assert rows[0]["n_flank"] == "NA"
    assert rows[0]["c_flank"] == "NaN"
    assert rows[2]["n_flank"] == "NAN"
    assert rows[2]["c_flank"] == "INF"
    # NA/NaN missing markers produce the exact same TAP score as blank flanks,
    # whereas canonical uppercase amino-acid flanks ("NAN"/"INF") are scored as real flanks.
    assert rows[0]["tap"] == rows[1]["tap"]
    assert rows[2]["tap"] != rows[1]["tap"]


def test_predict_table_cleans_missing_markers_in_alt_tpm_and_reference_peptide(
        tmp_path, monkeypatch):
    from mhctools.cli import args as cli_args
    from mhctools.pred import Kind, PeptideResult, Prediction

    seen_calls = []

    class _StubPresentation:
        def __init__(self, alleles=None):
            self.alleles = alleles or []

        def kind_support(self):
            return {Kind.pMHC_presentation: {"mhc_dependence": "single_allele", "mhc_class": "I"}}

        def predict(self, peptides, n_flanks=None, c_flanks=None, *, alt_tpm=None):
            seen_calls.append((list(peptides), list(alt_tpm or [])))
            return [
                PeptideResult(preds=(
                    Prediction(
                        kind=Kind.pMHC_presentation,
                        score=0.5 if tpm is None else 0.9,
                        peptide=p,
                        allele="HLA-A*02:01",
                        predictor_name="stub_pres",
                    ),
                ))
                for p, tpm in zip(peptides, alt_tpm or [None] * len(peptides))
            ]

    monkeypatch.setitem(cli_args.mhc_predictors, "class1-presentation", _StubPresentation)
    source, output = tmp_path / "in.csv", tmp_path / "out.csv"
    source.write_text(
        "peptide,allele,alt_tpm,reference_peptide\n"
        "SIINFEKLA,HLA-A*02:01,NA,NaN\n"
        "SIINFEKLA,HLA-A*02:01,NaN,NA\n"
        "SIINFEKLA,HLA-A*02:01,12.5,SIINFEKLV\n"
    )
    cli_main([
        "--input", str(source), "--out", str(output),
        "--alleles-column", "allele",
        "--predictor", "class1-presentation:pres:presentation",
    ])
    with output.open() as handle:
        rows = list(csv.DictReader(handle))
    assert [row["alt_tpm"] for row in rows] == ["NA", "NaN", "12.5"]
    assert [row["reference_peptide"] for row in rows] == ["NaN", "NA", "SIINFEKLV"]
    assert [float(row["pres"]) for row in rows] == [0.5, 0.5, 0.9]
    assert seen_calls == [(["SIINFEKLA", "SIINFEKLA"], [None, 12.5])]


def test_predict_table_streams_compressed_output_and_discards_partial_results(tmp_path):
    source, output, info = (tmp_path / name for name in ("in.csv", "out.csv.gz", "info.csv"))
    source.write_text("sample,peptide\n001,ALWGPDPAAAF\n002,ALWGPDPAAAF\n003,ALWGPDPAAAF\n")
    args = ["--input", str(source), "--out", str(output), "--predictor", "calis",
            "--predictor-info", str(info), "--chunk-size"]
    cli_main([*args, "2"])
    scored = pd.read_csv(output, dtype={"sample": str})
    assert scored["sample"].tolist() == ["001", "002", "003"]
    assert scored.calis_immunogenicity.nunique() == 1
    assert pd.read_csv(info).predictor.tolist() == ["calis"]
    previous = output.read_bytes(), info.read_bytes()
    source.write_text(source.read_text() + "004,too,many\n")
    for size in ("1", "0", "-1"):
        with pytest.raises(SystemExit):
            cli_main([*args, size])
        assert (output.read_bytes(), info.read_bytes()) == previous
