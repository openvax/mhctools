"""Native 4.1b output must map back onto zero-based protein coordinates."""

from pathlib import Path

import pytest

from mhctools import NetMHCpan41, NetMHCpan42
from mhctools.base_commandline_predictor import BaseCommandlinePredictor


SEQUENCE = "ACDEFGHIKLMN"


@pytest.mark.parametrize("predictor_class", [NetMHCpan41, NetMHCpan42])
@pytest.mark.parametrize("mode,suffix", [("binding_affinity", "ba"), ("elution_score", "el")])
def test_native_fixture_offsets_and_scores(monkeypatch, predictor_class, mode, suffix):
    # Parser selection belongs to the wrapper; avoid requiring a binary just
    # to construct it in the offline regression.
    monkeypatch.setattr(BaseCommandlinePredictor, "__init__",
                        lambda self, **kwargs: self.__dict__.update(kwargs))
    predictor = predictor_class(mode=mode)
    output = (Path(__file__).parent / "data" / f"netmhcpan41_offsets_{suffix}.txt").read_text()
    predictions = predictor.parse_output_fn(
        output, prediction_method_name="netMHCpan-4.1",
        sequence_key_mapping={"offset_probe": "original protein"})
    assert [p.offset for p in predictions] == [0, 1, 2, 3]
    assert [p.peptide for p in predictions] == [SEQUENCE[i:i + 9] for i in range(4)]
    assert all(p.source_sequence_name == "original protein" for p in predictions)
    assert all(p.allele == "HLA-A*02:01" for p in predictions)
    first = predictions[0]
    assert first.affinity == (pytest.approx(35192.55) if suffix == "ba" else None)
    assert first.score == pytest.approx(0.032458 if suffix == "ba" else 0.000417)
    assert first.percentile_rank == pytest.approx(56.398 if suffix == "ba" else 24.979)


@pytest.mark.requires_external_tool
@pytest.mark.parametrize("mode", ["binding_affinity", "elution_score"])
def test_real_netmhcpan41_protein_coordinates(mode):
    predictor = NetMHCpan41(alleles=["HLA-A*02:01"], mode=mode)
    predictions = predictor.predict_subsequences({"protein": SEQUENCE}, peptide_lengths=[9])
    assert [p.offset for p in predictions] == [0, 1, 2, 3]
    assert all(p.peptide == SEQUENCE[p.offset:p.offset + p.length] for p in predictions)


def test_affinity_score_zero_ic50_falls_back_without_inf_or_warning():
    import math
    import warnings
    from mhctools.parsing import _affinity_score

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        score = _affinity_score(0.0, 0.95)
        fallback = _affinity_score(0.0, None)
    assert not caught
    assert math.isfinite(score) and score == pytest.approx(0.95)
    assert math.isfinite(fallback) and fallback == 0.0


def test_check_stdout_error_ignores_paths_and_sequence_names_but_catches_errors():
    from mhctools.parsing import check_stdout_error

    benign = "\n".join([
        "# /opt/netmhc/bin/netMHCpan -f /tmp/test_error_dir/error/in.pep",
        "# PWD : /tmp/error/workdir",
        "# -f /tmp/error/in.pep File with the input data",
        "-" * 60,
        "    1  HLA-A*02:01  SIINFEKLL  error  0.50  100.0  1.0",
        "Protein error. Allele HLA-A*02:01. Number of high binders 0.",
    ])
    check_stdout_error(benign, "NetMHCpan")

    for bad in (
        "Error. NOT_AN_ALLELE cannot be found in hla_pseudo list\n",
        "# ERROR: invalid allele\n",
        "Fatal error while loading weights\n",
    ):
        with pytest.raises(ValueError, match="NetMHCpan failed"):
            check_stdout_error(bad, "NetMHCpan")
