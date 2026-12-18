# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Prediction DataFrame schema and batch conversion (#193, #745).

predict_peptides_dataframe (legacy/deprecated) and predict_proteins_dataframe
(current) must emit the same canonical column schema so downstream code can
treat rows from either path uniformly.
"""

import math
import warnings

import pandas as pd
import pytest

from mhctools import (
    Kind,
    PeptideInput,
    PeptideResult,
    Prediction,
    RandomBindingPredictor,
    peptide_results_dataframe,
    sample_results_dataframe,
)
from mhctools.pred import COLUMNS


def _peptides_df(p, peptides):
    # predict_peptides_dataframe emits DeprecationWarning; silence here so
    # the fixture doesn't pollute every assertion.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        return p.predict_peptides_dataframe(peptides)


def test_peptides_and_proteins_dataframes_share_schema():
    p = RandomBindingPredictor(
        alleles=["HLA-A*02:01"], default_peptide_lengths=[9],
    )
    df_peptides = _peptides_df(p, ["SIINFEKLA"])
    df_proteins = p.predict_proteins_dataframe({"src": "MASIINFEKLA"})

    assert list(df_peptides.columns) == list(COLUMNS), (
        "predict_peptides_dataframe must emit canonical COLUMNS schema "
        "(was previously missing predictor_version, kind, value and used "
        "prediction_method_name; see #193)"
    )
    assert list(df_proteins.columns) == list(COLUMNS)
    assert list(df_peptides.columns) == list(df_proteins.columns)


def test_peptides_dataframe_has_predictor_identity_columns():
    """Downstream (e.g. topiary CachedPredictor) needs a stable
    (predictor_name, predictor_version) identity on every row."""
    p = RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    df = _peptides_df(p, ["SIINFEKLA"])
    assert "predictor_name" in df.columns
    assert "predictor_version" in df.columns
    assert "kind" in df.columns
    assert "value" in df.columns
    # legacy name must not reappear
    assert "prediction_method_name" not in df.columns
    # canonical name is populated (RandomBindingPredictor sets it)
    assert df["predictor_name"].iloc[0] != ""


def test_peptides_dataframe_emits_deprecation_warning():
    """Callers on the legacy path should get a runtime signal to migrate
    to predict_dataframe()."""
    p = RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    with pytest.warns(DeprecationWarning, match="predict_peptides_dataframe"):
        p.predict_peptides_dataframe(["SIINFEKLA"])


def test_batch_preserves_occurrence_dtypes_and_missing_values():
    peptide = PeptideInput("GILGFVFTL", occurrence_id="first", source_start=7,
                           source_sequence_name="matrix")
    scored = PeptideResult((
        Prediction(Kind.pMHC_affinity, score=0.8, value=45.0,
                   peptide_input=peptide, cache_key="affinity-key"),
        Prediction(Kind.pMHC_presentation, score=0.7, peptide=peptide.sequence),
    ))
    missing = PeptideResult((
        Prediction(Kind.pMHC_affinity, score=None, peptide="NLVPMVATV"),
    ))
    results = [scored, missing, scored]
    expected = pd.concat([
        pd.DataFrame([p.to_row("s") for p in result.preds], columns=COLUMNS)
        for result in results
    ], ignore_index=True)
    frame = peptide_results_dataframe(iter(results), sample_name="s")
    pd.testing.assert_frame_equal(frame, expected, check_exact=True)
    assert math.isnan(frame.value.iloc[1])
    assert frame.value.iloc[2] is None
    assert frame.peptide_input.iloc[0] == peptide.to_dict()
    assert frame.cache_key.iloc[0] == "affinity-key"
    assert frame.measurement_context.iloc[2]["status"] == "missing"


def test_empty_occurrences_preserve_schema_and_concat_dtypes():
    empty = pd.DataFrame(columns=COLUMNS)
    for results in ([], [PeptideResult()], {}, {"short": []}):
        pd.testing.assert_frame_equal(peptide_results_dataframe(results), empty)
    result = PeptideResult((
        Prediction(Kind.pMHC_presentation, score=0.7, peptide="GILGFVFTL"),
    ))
    frame = peptide_results_dataframe([PeptideResult(), result])
    expected = pd.concat([empty, result.to_dataframe()], ignore_index=True)
    pd.testing.assert_frame_equal(frame, expected, check_exact=True)


def test_batch_preserves_sample_and_protein_order():
    predictor = RandomBindingPredictor(alleles=["HLA-A*02:01", "HLA-B*07:02"])
    scan = predictor.predict_proteins(
        {"second": "GILGFVFTLGILGFVFTL", "first": "GILGFVFTL"}, [9])
    samples = {"s2": scan, "s1": scan}
    expected = pd.concat([
        result.to_dataframe(sample)
        for sample, proteins in samples.items()
        for results in proteins.values()
        for result in results
    ], ignore_index=True)
    pd.testing.assert_frame_equal(
        sample_results_dataframe(samples), expected, check_exact=True)
