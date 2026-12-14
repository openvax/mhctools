"""Tests for Repitope (Ogishi & Yotsuyanagi 2019) immunogenicity predictor."""

import os
from pathlib import Path
import sys

import pandas as pd
import pytest

from mhctools import (
    Kind,
    Repitope,
    UnsupportedResidueError,
    load_repitope_score_table,
    repitope_runtime_available,
)

# Canonical validation scores from ImmFerNo ScoreDF_MHCI_RepitopeV3.csv (#685)
CANONICAL_REPITOPE_SCORES = {
    "GILGFVFTL": (0.9776, 0.010371351764023394),
    "NLVPMVATV": (0.6460, 0.07507340961598852),
    "ELAGIGILTV": (0.7444, 0.10035565850556694),
    "AAAAAAAAK": (0.0676, 0.20218165163633003),
    "AAAGAAVTV": (0.5320, 0.08180471859770276),
}


def _write_score_table(path: Path) -> Path:
    df = pd.DataFrame([
        {
            "Peptide": pep,
            "ImmunogenicityScore": score,
            "ImmunogenicityScore.cv": cv,
        }
        for pep, (score, cv) in CANONICAL_REPITOPE_SCORES.items()
    ])
    df.to_csv(path, index=False)
    return path


def _make_fake_data_dir(tmp_path: Path) -> Path:
    data_dir = tmp_path / "repitope_data"
    data_dir.mkdir(parents=True)
    (data_dir / "FragmentLibrary_TCRSet_Public_RepitopeV3.fst").write_bytes(b"fst-fraglib")
    (data_dir / "FeatureDF_MHCI_Weighted.10000_RepitopeV3.fst").write_bytes(b"fst-features")
    (data_dir / "Repitope_MHCI_Human_Model.rds").write_bytes(b"rds-model")
    return data_dir


def test_repitope_table_backend_matches_canonical_fixtures(tmp_path, monkeypatch):
    csv_path = _write_score_table(tmp_path / "ScoreDF_MHCI_RepitopeV3.csv")
    table, sha256 = load_repitope_score_table(csv_path)
    assert len(table) == len(CANONICAL_REPITOPE_SCORES)
    assert table["GILGFVFTL"][0] == pytest.approx(0.9776)

    with pytest.raises(ValueError, match="SHA256 mismatch"):
        load_repitope_score_table(csv_path, expected_sha256="0" * 64)

    predictor = Repitope(score_table_path=csv_path, score_table_sha256=sha256)
    assert predictor.backend == "table"
    assert predictor.kind_support() == {
        Kind.immunogenicity: {"mhc_dependence": "none", "mhc_class": "I"},
    }
    assert sha256[:12] in predictor.predictor_version

    peptides = ["GILGFVFTL", "NLVPMVATV", "ELAGIGILTV", "GILGFVFTL"]
    results = predictor.predict(peptides)
    assert len(results) == 4
    assert [r.immunogenicity.score for r in results] == pytest.approx(
        [0.9776, 0.6460, 0.7444, 0.9776])
    assert all(r.immunogenicity.allele == "" for r in results)
    assert results[0].immunogenicity.measurement_context.score_semantics == "repitope-cpp-immunogenicity"

    df = predictor.predict_dataframe(["GILGFVFTL", "AAAAAAAAK"])
    assert list(df["peptide"]) == ["GILGFVFTL", "AAAAAAAAK"]
    assert list(df["score"]) == pytest.approx([0.9776, 0.0676])

    # Missing peptide fails loudly rather than silently falling back
    with pytest.raises(KeyError, match="missing 1 peptide"):
        predictor.predict(["SIINFEKL"])

    # Environment variable resolution works cleanly
    monkeypatch.setenv("REPITOPE_SCORE_TABLE", str(csv_path))
    env_predictor = Repitope()
    assert env_predictor.backend == "table"
    assert env_predictor.predict("GILGFVFTL")[0].immunogenicity.score == pytest.approx(0.9776)


@pytest.mark.skipif(os.name != "posix", reason="POSIX executable stub")
def test_repitope_docker_backend_fast_and_full_modes(tmp_path):
    data_dir = _make_fake_data_dir(tmp_path)
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    fake_docker = fake_bin / "docker"
    # Fake docker launcher: parses -v <host_work>:/work and writes scores.csv
    fake_docker.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "from pathlib import Path\n"
        "import pandas as pd\n"
        "args = sys.argv[1:]\n"
        "if args[:2] == ['image', 'inspect']:\n"
        "    print('[{\"Id\": \"sha256:fake\"}]')\n"
        "    sys.exit(0)\n"
        "work = None\n"
        "for i, tok in enumerate(args):\n"
        "    if tok == '-v' and args[i + 1].endswith(':/work'):\n"
        "        work = Path(args[i + 1].split(':/work')[0])\n"
        "assert work is not None\n"
        "in_df = pd.read_csv(work / 'peptides.csv')\n"
        "is_fast = '/app/run_repitope_fast.R' in args\n"
        "rows = []\n"
        "for pep in in_df['Peptide']:\n"
        "    row = {\n"
        "        'Peptide': pep,\n"
        "        'ImmunogenicityScore': 0.9776 if pep == 'GILGFVFTL' else 0.6460,\n"
        "        'ImmunogenicityScore.cv': 0.01,\n"
        "        'ScoringPath': 'internal_cv' if is_fast else 'full_prioritization',\n"
        "    }\n"
        "    if not is_fast:\n"
        "        row['EscapePotential'] = 0.25\n"
        "        row['ImmunogenicityScore_Cluster_Average'] = 0.81\n"
        "    rows.append(row)\n"
        "pd.DataFrame(rows).to_csv(work / 'scores.csv', index=False)\n"
    )
    fake_docker.chmod(0o755)

    ok, detail = repitope_runtime_available(
        "docker", docker_executable=str(fake_docker), docker_image="repitope:3.1.7")
    assert ok is True
    assert "repitope:3.1.7" in detail

    fast_pred = Repitope(
        backend="docker",
        repitope_data_dir=data_dir,
        docker_executable=str(fake_docker),
        docker_image="repitope:3.1.7",
        fast_mode=True,
    )
    results = fast_pred.predict(["GILGFVFTL", "NLVPMVATV"])
    assert [r.immunogenicity.score for r in results] == pytest.approx([0.9776, 0.6460])
    with pytest.raises(ValueError, match="fast_mode=False"):
        fast_pred.predict_escape_potential(["GILGFVFTL"])
    with pytest.raises(ValueError, match="fast_mode=False"):
        fast_pred.predict_cluster_average(["GILGFVFTL"])

    full_pred = Repitope(
        backend="docker",
        repitope_data_dir=data_dir,
        docker_executable=str(fake_docker),
        docker_image="repitope:3.1.7",
        fast_mode=False,
    )
    assert full_pred.predict_escape_potential(["GILGFVFTL"]) == pytest.approx([0.25])
    assert full_pred.predict_cluster_average(["GILGFVFTL"]) == pytest.approx([0.81])


@pytest.mark.skipif(os.name != "posix", reason="POSIX executable stub")
def test_repitope_rscript_backend_and_error_handling(tmp_path):
    data_dir = _make_fake_data_dir(tmp_path)
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    fake_r = fake_bin / "Rscript"
    fake_r.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "from pathlib import Path\n"
        "import pandas as pd\n"
        "args = sys.argv[1:]\n"
        "if args[0] == '-e':\n"
        "    print('3.1.7')\n"
        "    sys.exit(0)\n"
        "in_csv = Path(args[args.index('--peptides') + 1])\n"
        "out_csv = Path(args[args.index('--output') + 1])\n"
        "df = pd.read_csv(in_csv)\n"
        "if 'FAILPEPT' in df['Peptide'].tolist():\n"
        "    print('simulated R error', file=sys.stderr)\n"
        "    sys.exit(1)\n"
        "pd.DataFrame({\n"
        "    'Peptide': df['Peptide'],\n"
        "    'ImmunogenicityScore': [0.7444] * len(df),\n"
        "    'ImmunogenicityScore.cv': [0.10] * len(df),\n"
        "    'ScoringPath': ['predict'] * len(df),\n"
        "}).to_csv(out_csv, index=False)\n"
    )
    fake_r.chmod(0o755)

    ok, detail = repitope_runtime_available("rscript", rscript_executable=str(fake_r))
    assert ok is True
    assert "3.1.7" in detail

    predictor = Repitope(
        backend="rscript",
        repitope_data_dir=data_dir,
        rscript_executable=str(fake_r),
        mode="predict",
    )
    res = predictor.predict(["ELAGIGILTV"])
    assert res[0].immunogenicity.score == pytest.approx(0.7444)

    with pytest.raises(RuntimeError, match="simulated R error"):
        predictor.predict(["FAILPEPT"])


def test_repitope_validation_and_empty_inputs(tmp_path):
    csv_path = _write_score_table(tmp_path / "scores.csv")
    predictor = Repitope(score_table_path=csv_path)
    assert predictor.predict([]) == []
    assert predictor.predict_detailed([]).empty

    with pytest.raises(ValueError, match="length 8-11"):
        predictor.predict(["GILGFVF"])
    with pytest.raises(ValueError, match="length 8-11"):
        predictor.predict(["GILGFVFTLAAA"])
    with pytest.raises(UnsupportedResidueError):
        predictor.predict(["GILGFXFTL"])
    with pytest.raises(ValueError, match="backend must be"):
        Repitope(backend="invalid", score_table_path=csv_path)
    with pytest.raises(ValueError, match="mode must be"):
        Repitope(mode="invalid", score_table_path=csv_path)
    with pytest.raises(ValueError, match="java_mem"):
        Repitope(java_mem="bad", score_table_path=csv_path)
    with pytest.raises(ValueError, match="cores"):
        Repitope(cores=0, score_table_path=csv_path)
