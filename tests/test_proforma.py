"""Strict HUPO-PSI ProForma 2.0, hitlist normalization, and modified-peptide contracts."""

from dataclasses import replace
import json

import pytest

from mhctools import (
    CavacoHalfLife,
    CleavageResult,
    DPP4qPISA,
    ITCellCleavage,
    PeptideContext,
    PeptideInput,
    PhageScout,
    cleavage_models,
    estimate_assay_parent_fraction,
    format_proforma,
    get_cleavage_model,
    load_cleavage_batch,
    parse_hitlist_peptidoform,
    parse_proforma,
    predict_cleavage_batch,
    write_cleavage_batch,
)
from mhctools.benchmark import (
    AssayMeasurement,
    evaluate_benchmark,
    predict_cleavage_measurements,
    resolve_cleavage_peptide,
)
from mhctools.cleavage_calibration import (
    BondAssayDomain,
    BondCleavageObservation,
    fit_bond_cleavage_calibration,
)
from mhctools.cli.script import main
from mhctools.peptide_input import sequence_only_chemistry_error
from mhctools.substrate_reference import PeptidaseSubstrateReference


@pytest.mark.parametrize("raw,expected_seq,expected_n,expected_c,expected_mods,expected_unloc,canonical", [
    (
        "SIINFEKL",
        "SIINFEKL", "free", "free", (), (),
        "SIINFEKL",
    ),
    (
        "[Acetyl]-PEPTIDE",
        "PEPTIDE", "acetylated", "free", (), (),
        "[Acetyl]-PEPTIDE",
    ),
    (
        "[Gln->pyro-Glu]-QLYENKPRRPYIL",
        "QLYENKPRRPYIL", "pyroglutamyl", "free", (), (),
        "[Gln->pyro-Glu]-QLYENKPRRPYIL",
    ),
    (
        "[Pyro-glu]-QLYENKPRRPYIL",
        "QLYENKPRRPYIL", "pyroglutamyl", "free", (), (),
        "[Gln->pyro-Glu]-QLYENKPRRPYIL",
    ),
    (
        "[Glu->pyro-Glu]-ELYENKPRRPYIL",
        "ELYENKPRRPYIL", "pyroglutamyl", "free", (), (),
        "[Glu->pyro-Glu]-ELYENKPRRPYIL",
    ),
    (
        "[Formyl]-MKWVTFISLL",
        "MKWVTFISLL", "formylated", "free", (), (),
        "[Formyl]-MKWVTFISLL",
    ),
    (
        "RPKPQQFFGLM-[Amidated]",
        "RPKPQQFFGLM", "free", "amidated", (), (),
        "RPKPQQFFGLM-[Amidated]",
    ),
    (
        "[Acetyl]-AMFR-[ACC]",
        "AMFR", "acetylated", "acc", (), (),
        "[Acetyl]-AMFR-[ACC]",
    ),
    (
        "KAFK-[AMC]",
        "KAFK", "free", "amc", (), (),
        "KAFK-[AMC]",
    ),
    (
        "[Acetyl]-RM[Met(O2)]YR-[pNA]",
        "RMYR", "acetylated", "pna", ((2, "Met(O2)"),), (),
        "[Acetyl]-RM[Met(O2)]YR-[pNA]",
    ),
    (
        "PEPTIDE-[Methyl]",
        "PEPTIDE", "free", "methyl_ester", (), (),
        "PEPTIDE-[Methyl]",
    ),
    (
        "GP[4-Hyp]LGP[Hydroxyl]L",
        "GPLGPL", "free", "free", ((2, "Hydroxyl"), (5, "Hydroxyl")), (),
        "GP[Hydroxyl]LGP[Hydroxyl]L",
    ),
    (
        "HA[Aib]EGTFTSDVSS[D-Ser]YLEGQAA[D-Ala]KEFIAWLVKGRG",
        "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG",
        "free", "free",
        ((2, "Aib"), (12, "D-Ser"), (19, "D-Ala")), (),
        "HA[Aib]EGTFTSDVSS[D-Ser]YLEGQAA[D-Ala]KEFIAWLVKGRG",
    ),
    (
        "M[Oxidation]K[Methyl][Acetyl]Q[Deamidated]R[Citrullination]S[Phospho]",
        "MKQRS", "free", "free",
        ((1, "Oxidation"), (2, "Acetyl"), (2, "Methyl"), (3, "Deamidated"),
         (4, "Citrullination"), (5, "Phospho")),
        (),
        "M[Oxidation]K[Acetyl][Methyl]Q[Deamidated]R[Citrullination]S[Phospho]",
    ),
    (
        "[Phospho]?EMEVTSESPEK",
        "EMEVTSESPEK", "free", "free", (), ("Phospho",),
        "[Phospho]?EMEVTSESPEK",
    ),
    (
        "[Phospho][Oxidation]?EMEVTSESPEK",
        "EMEVTSESPEK", "free", "free", (), ("Oxidation", "Phospho"),
        "[Oxidation][Phospho]?EMEVTSESPEK",
    ),
    (
        "[Phospho]?[Oxidation]?EMEVTSESPEK",
        "EMEVTSESPEK", "free", "free", (), ("Oxidation", "Phospho"),
        "[Oxidation][Phospho]?EMEVTSESPEK",
    ),
    (
        "[Phospho]^2?EMEVTSESPEK",
        "EMEVTSESPEK", "free", "free", (), ("Phospho", "Phospho"),
        "[Phospho][Phospho]?EMEVTSESPEK",
    ),
    (
        "[Phospho]?[Acetyl]-EM[Oxidation]EVTS-[Amidated]",
        "EMEVTS", "acetylated", "amidated", ((2, "Oxidation"),), ("Phospho",),
        "[Phospho]?[Acetyl]-EM[Oxidation]EVTS-[Amidated]",
    ),
    (
        "S[Phospho][Phospho]A",
        "SA", "free", "free", ((1, "Phospho"),), (),
        "S[Phospho]A",
    ),
    (
        "M[+15.9949]AA",
        "MAA", "free", "free", ((1, "+15.9949"),), (),
        "M[+15.9949]AA",
    ),
])
def test_proforma_parse_and_canonical_round_trip(
    raw, expected_seq, expected_n, expected_c, expected_mods, expected_unloc, canonical,
):
    peptide = PeptideInput.from_proforma(raw)
    assert peptide == parse_proforma(raw)
    assert peptide.sequence == expected_seq
    assert peptide.n_term == expected_n
    assert peptide.c_term == expected_c
    assert peptide.modifications == expected_mods
    assert peptide.unlocalized_modifications == expected_unloc
    assert peptide.to_proforma() == canonical
    assert format_proforma(peptide) == canonical
    assert PeptideInput.from_proforma(canonical) == peptide


@pytest.mark.parametrize("malformed", [
    "",
    "   ",
    " PEPTIDE",
    "PEPTIDE ",
    "PEP\nTIDE",
    "siinfekl",
    "SIINXEKL",
    "SIINBEKL",
    "[Acetyl]PEPTIDE",
    "[Acetyl]-",
    "[Phospho]?",
    "-PEPTIDE",
    "PEPTIDE-",
    "PEP-TIDE",
    "PEPTIDE-[Amidated]A",
    "PEPTIDE-[Amidated]-[AMC]",
    "[Acetyl]-[Formyl]-PEPTIDE",
    "[Acetyl][Formyl]-PEPTIDE",
    "[Acetyl]^2-PEPTIDE",
    "M[]A",
    "M[   ]A",
    "M[ Oxidation]A",
    "M[Oxidation",
    "MOxidation]",
    "M[Ox[id]]A",
    "M[Oxidation]?A",
    "?PEPTIDE",
    "[Phospho]^0?PEPTIDE",
    "[Phospho]^abc?PEPTIDE",
    "[NotARealNTerm]-PEPTIDE",
    "PEPTIDE-[NotARealCTerm]",
])
def test_malformed_proforma_raises_value_error(malformed):
    with pytest.raises(ValueError):
        PeptideInput.from_proforma(malformed)


def test_to_proforma_rejects_unknown_termini_and_attachments():
    with pytest.raises(ValueError, match="n_term='unknown'"):
        PeptideInput("SIINFEKL", n_term="unknown").to_proforma()
    with pytest.raises(ValueError, match="c_term='unknown'"):
        PeptideInput("SIINFEKL", c_term="unknown").to_proforma()
    with pytest.raises(ValueError, match="attachments"):
        PeptideInput("SIINFEKL", attachments=(("residue:4", "FITC"),)).to_proforma()


def test_from_proforma_preserves_provenance_and_context():
    ctx = PeptideContext(matrix="buffer", study_id="knight1995")
    peptide = PeptideInput.from_proforma(
        "GP[4-Hyp]L",
        occurrence_id="occ-1",
        source_sequence_name="synthetic",
        source_start=6,
        source_gene="SYN",
        source_species="Homo sapiens",
        context=ctx,
    )
    assert peptide.modifications == ((2, "Hydroxyl"),)
    assert peptide.occurrence_id == "occ-1"
    assert peptide.source_sequence_name == "synthetic"
    assert peptide.source_start == 6
    assert peptide.source_gene == "SYN"
    assert peptide.source_species == "Homo sapiens"
    assert peptide.context == ctx


def test_hitlist_dialects_normalize_to_strict_proforma():
    p1 = parse_hitlist_peptidoform("ASDFMKL", "OX:M5;PHOS:S2")
    assert p1 == PeptideInput.from_hitlist("ASDFMKL", "OX:M5;PHOS:S2")
    assert p1.modifications == ((2, "Phospho"), (5, "Oxidation"))
    assert p1.to_proforma() == "AS[Phospho]DFM[Oxidation]KL"

    p2 = parse_hitlist_peptidoform(
        "ACDEFGHIKLMNPQRC", "Nterm:nterm_acetylation;C16:cys_carbamidomethyl"
    )
    assert p2.n_term == "acetylated"
    assert p2.modifications == ((16, "Carbamidomethyl"),)
    assert p2.to_proforma() == "[Acetyl]-ACDEFGHIKLMNPQRC[Carbamidomethyl]"

    p3 = parse_hitlist_peptidoform("LQPFPQPQ[Deamidated]LPY")
    assert p3.sequence == "LQPFPQPQLPY"
    assert p3.modifications == ((8, "Deamidated"),)
    assert p3.to_proforma() == "LQPFPQPQ[Deamidated]LPY"

    p4 = parse_hitlist_peptidoform("QLYENKPRRPYIL", "Q1:pyro_glu")
    assert p4.n_term == "pyroglutamyl"
    assert p4.modifications == ()
    assert p4.to_proforma() == "[Gln->pyro-Glu]-QLYENKPRRPYIL"

    p5 = parse_hitlist_peptidoform("AMVSEFLKQ", "met_ox")
    assert p5.modifications == ()
    assert p5.unlocalized_modifications == ("Oxidation",)
    assert p5.to_proforma() == "[Oxidation]?AMVSEFLKQ"

    # Separate bare modification and site columns pair cleanly.
    p6 = parse_hitlist_peptidoform(
        "ASDFMKL", "met_ox;phospho", modification_sites="M5;S2"
    )
    assert p6 == p1

    # Summary mods + localized sites do not double-count localized mods as unlocalized.
    p7 = parse_hitlist_peptidoform(
        "ASDFMKL", "met_ox;phospho", modification_sites="OX:M5;PHOS:S2"
    )
    assert p7 == p1

    # Unlocalized remainder is kept when only one of two mods has a site.
    p8 = parse_hitlist_peptidoform(
        "ASDFMKL", "met_ox;deamidation", modification_sites="OX:M5"
    )
    assert p8.modifications == ((5, "Oxidation"),)
    assert p8.unlocalized_modifications == ("Deamidated",)
    assert p8.to_proforma() == "[Deamidated]?ASDFM[Oxidation]KL"

    # Ontology CV prefixes (UNIMOD:35) are not misparsed as residue position 35.
    p9 = parse_hitlist_peptidoform("AMVSEFLKQ", "UNIMOD:35")
    assert p9.unlocalized_modifications == ("Oxidation",)
    assert p9.to_proforma() == "[Oxidation]?AMVSEFLKQ"

    # Empty / null markers yield unmodified canonical free peptide.
    assert parse_hitlist_peptidoform("SIINFEKL", "none") == PeptideInput("SIINFEKL")
    assert parse_hitlist_peptidoform("SIINFEKL", "") == PeptideInput("SIINFEKL")


def test_hitlist_normalizer_rejects_inconsistent_sites_and_termini():
    with pytest.raises(ValueError, match="expects residue 'M' at position 2"):
        parse_hitlist_peptidoform("ASDFMKL", "OX:M2")
    with pytest.raises(ValueError, match="exceeds sequence length"):
        parse_hitlist_peptidoform("ASDFMKL", "OX:M20")
    with pytest.raises(ValueError, match="Conflicting N-terminal"):
        parse_hitlist_peptidoform("[Acetyl]-QLYENK", "Q1:pyro_glu")
    with pytest.raises(ValueError, match="requires N-terminal Q or E"):
        parse_hitlist_peptidoform("ALYENK", "1:pyro_glu")
    with pytest.raises(ValueError, match="Cannot pair"):
        parse_hitlist_peptidoform("ASDFMKL", "met_ox;phospho", modification_sites="M5;S2;D3")


def test_fragment_reindexes_localized_modifications_and_rejects_unlocalized():
    parent = PeptideInput.from_proforma(
        "GP[Hydroxyl]LGP[Hydroxyl]L", source_sequence_name="oligomer", source_start=10
    )
    frag = parent.fragment(3, 6, n_term="free", c_term="free")
    assert frag.sequence == "GPL"
    assert frag.modifications == ((2, "Hydroxyl"),)
    assert frag.source_start == 13
    assert frag.to_proforma() == "GP[Hydroxyl]L"

    unmodified_slice = parent.fragment(2, 4, n_term="free", c_term="free")
    assert unmodified_slice.sequence == "LG"
    assert unmodified_slice.modifications == ()

    unloc = PeptideInput.from_proforma("[Phospho]?EMEVTSESPEK")
    with pytest.raises(ValueError, match="unlocalized modifications"):
        unloc.fragment(1, 5, n_term="free", c_term="free")
    # Full-length slice preserves unlocalized modifications.
    full = unloc.fragment(0, len(unloc.sequence), n_term="free", c_term="free")
    assert full == unloc


def test_modified_peptide_identity_and_serialization():
    base = PeptideInput("GPLGPL")
    mod_a = PeptideInput.from_proforma("GP[Hydroxyl]LGPL")
    mod_b = PeptideInput.from_proforma("GP[4-Hyp]LGPL")
    mod_c = PeptideInput.from_proforma("GPLGP[Hydroxyl]L")
    unloc = PeptideInput.from_proforma("[Hydroxyl]?GPLGPL")

    assert mod_a == mod_b
    assert mod_a.chemical_identity_sha256 == mod_b.chemical_identity_sha256
    assert len({
        base.chemical_identity_sha256,
        mod_a.chemical_identity_sha256,
        mod_c.chemical_identity_sha256,
        unloc.chemical_identity_sha256,
    }) == 4
    assert base.to_dict(compact=True) == {
        "sequence": "GPLGPL", "n_term": "free", "c_term": "free",
    }
    compact_mod = mod_a.to_dict(compact=True)
    assert compact_mod["modifications"] == ((2, "Hydroxyl"),)
    assert "unlocalized_modifications" not in compact_mod
    restored = PeptideInput.from_dict(json.loads(json.dumps(mod_a.to_dict())))
    assert restored == mod_a
    restored_unloc = PeptideInput.from_dict(json.loads(json.dumps(unloc.to_dict())))
    assert restored_unloc == unloc


def test_every_canonical_cleavage_model_abstains_on_modified_peptides():
    localized = PeptideInput.from_proforma("HA[Aib]EGTFTSDVSS[D-Ser]YLEGQAA[D-Ala]KEFIAWLVKGRG")
    unlocalized = PeptideInput.from_proforma("[Phospho]?RPPGFSPFR")
    pyro = PeptideInput.from_proforma("[Gln->pyro-Glu]-QLYENKPRRPYIL")
    pna = PeptideInput.from_proforma("[Acetyl]-RM[Met(O2)]YR-[pNA]")

    for model in cleavage_models():
        if model.evidence == "substrate_reference":
            continue
        predictor = get_cleavage_model(model.name)
        if getattr(predictor, "requires_activation", False):
            predictor = get_cleavage_model(model.name, enzyme_state="active")
        for sample in (localized, unlocalized, pyro, pna):
            result = predictor.predict(sample)
            assert result.unsupported_reason, (model.name, sample.to_proforma())
            assert not result.sites, (model.name, sample.to_proforma())

    # Direct quantitative predictor checks (DPP4, ITCell, PhageScout, Pepsickle, assay fractions).
    assert DPP4qPISA().estimate_keane_fraction(localized, minutes=10)["status"] == "unassessed"
    assert estimate_assay_parent_fraction(localized, enzyme="DPP4")["status"] == "unassessed"
    assert estimate_assay_parent_fraction(localized, enzyme="FAP")["status"] == "unassessed"
    assert ITCellCleavage("S").predict(localized).unsupported_reason
    assert ITCellCleavage("H").predict(unlocalized).unsupported_reason
    assert PhageScout("ELANE").predict(localized).unsupported_reason

    from mhctools.pepsickle import Pepsickle
    pepsickle = Pepsickle()
    fake_model = Pepsickle._cleavage_model_from_identity(True, None, "epitope", None)
    assert pepsickle._canonical_result(localized, fake_model, None).unsupported_reason
    assert pepsickle._canonical_result(unlocalized, fake_model, None).unsupported_reason

    # ERAMERCleavage abstains before consulting PWM weights.
    from mhctools.eramer_cleavage import ERAMERCleavage
    eramer = object.__new__(ERAMERCleavage)
    eramer.model = ERAMERCleavage.model
    eramer._weights = {}
    assert eramer.predict(PeptideInput.from_proforma("LAAAFG[Oxidation]AAA")).unsupported_reason
    assert eramer.predict(PeptideInput.from_proforma("[Phospho]?LAAAFGAAA")).unsupported_reason


def test_bond_calibration_and_sequence_only_predictors_reject_modified_peptides():
    domain = BondAssayDomain(
        endpoint="site_cleavage",
        enzyme="DPP4",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.1,
        matrix="buffer",
        ph=7.4,
        temperature_c=37.0,
        exposure_minutes=30.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="fixture assay",
    )
    obs = [
        BondCleavageObservation("o1", "https://example.org", "s1", "famA", "HAEGT", 2, 0.9, True, 2.5, domain),
        BondCleavageObservation("o2", "https://example.org", "s1", "famA", "HPEGT", 2, 0.0, False, -1.0, domain),
        BondCleavageObservation("o3", "https://example.org", "s1", "famB", "YAEGT", 2, 0.85, True, 2.0, domain),
        BondCleavageObservation("o4", "https://example.org", "s1", "famB", "DPEGT", 2, 0.01, False, -0.8, domain),
    ]
    cal = fit_bond_cleavage_calibration(obs, model_name="dpp4-qpisa")
    out = cal.predict_bond_fraction(PeptideInput.from_proforma("HA[Aib]EGT"), 2, 2.0)
    assert out["status"] == "unassessed"
    assert "Residue modifications" in out["reason"]

    for item, expected in (
        (PeptideInput.from_proforma("S[Phospho]IINFEKL"), "residue modifications"),
        (PeptideInput.from_proforma("[Phospho]?SIINFEKL"), "unlocalized modifications"),
        (PeptideInput.from_proforma("[Gln->pyro-Glu]-QLYENK"), "N-terminal"),
        (PeptideInput.from_proforma("KAFK-[AMC]"), "C-terminal"),
    ):
        err = sequence_only_chemistry_error(item)
        assert err is not None and expected in err

    with pytest.raises(ValueError, match="residue modifications"):
        CavacoHalfLife().predict([PeptideInput.from_proforma("S[Phospho]IINFEKL")])


def test_substrate_reference_exact_modified_lookup_for_thop1_and_ide():
    thop1 = get_cleavage_model("thop1-observed")
    ghypl6 = PeptideInput.from_proforma(
        "GP[Hydroxyl]LGP[Hydroxyl]LGP[Hydroxyl]LGP[Hydroxyl]LGP[Hydroxyl]LGP[Hydroxyl]L"
    )
    ghypl6_alias = PeptideInput.from_proforma(
        "GP[4-Hyp]LGP[4-Hyp]LGP[4-Hyp]LGP[4-Hyp]LGP[4-Hyp]LGP[4-Hyp]L"
    )
    assert ghypl6 == ghypl6_alias

    res = thop1.predict(ghypl6)
    assert res.substrate_observation == "no_cleavage_detected"
    assert res.sites == ()
    assert res.unsupported_reason is None
    assert dict(res.conditions)["source_measurement_id"] == "knight1995-thop1-ghypl6"
    assert CleavageResult.from_dict(res.to_dict()) == res

    # Unmodified (GPL)6 is chemically distinct and MUST abstain rather than match (Gly-Hyp-Leu)6.
    assert thop1.predict("GPLGPLGPLGPLGPLGPL").unsupported_reason is not None

    ide = get_cleavage_model("ide-observed")
    dsa_glp1 = PeptideInput.from_proforma("HA[Aib]EGTFTSDVSS[D-Ser]YLEGQAA[D-Ala]KEFIAWLVKGRG")
    dsa_res = ide.predict(dsa_glp1)
    assert dsa_res.substrate_observation == "no_cleavage_detected"
    assert dsa_res.sites == ()
    assert dsa_res.unsupported_reason is None
    assert dict(dsa_res.conditions)["source_measurement_id"] == "zhang2026-ide-dsa-glp1"

    # Unmodified WT GLP-1(7-37) still resolves cleavage_reported at bonds 12 and 19.
    wt_res = ide.predict("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG")
    assert wt_res.substrate_observation == "cleavage_reported"
    assert [s.bond for s in wt_res.sites] == [12, 19]

    # PeptidaseSubstrateReference also supports proforma-specified catalog cases directly.
    metadata = dict(
        name="proforma-fixture", version="1", enzyme="FIX", uniprot="P00000",
        species="Homo sapiens", compartments=("cytosol",),
        evidence="substrate_reference", references=("https://example.org",),
        assay="fixture", limitations="fixture",
    )
    ref = PeptidaseSubstrateReference(metadata, [dict(
        proforma="S[Phospho]IINFEKL",
        conditions={}, source="https://example.org", source_measurement_id="m1",
        bonds=[], interpretation="no cleavage", substrate_observation="no_cleavage_detected",
    )])
    assert ref.predict(PeptideInput.from_proforma("S[Phospho]IINFEKL")).substrate_observation == "no_cleavage_detected"
    assert ref.predict("SIINFEKL").unsupported_reason is not None


def test_benchmark_proforma_chemistry_and_unrepresented_abstention():
    # Generic proforma:<ProForma> works for reference lookups and abstains cleanly on motif rules.
    m_thop1 = AssayMeasurement(
        measurement_id="m-ghypl6",
        source_measurement_id="knight1995-thop1-ghypl6",
        source="https://pubmed.ncbi.nlm.nih.gov/7755557/",
        dataset="fixture",
        study="knight1995",
        assay="purified THOP1",
        sequence="GPLGPLGPLGPLGPLGPL",
        chemistry="proforma:" + "GP[Hydroxyl]L" * 6,
        endpoint="substrate_depletion",
        units="binary",
        species="Homo sapiens",
        matrix="buffer",
        value=0,
        split="reference",
        enzyme="THOP1",
    )
    m_motif = AssayMeasurement(
        measurement_id="m-motif-mod",
        source_measurement_id="fixture-mod",
        source="https://example.org",
        dataset="fixture",
        study="fixture",
        assay="fixture",
        sequence="HAEGT",
        chemistry="proforma:HA[Aib]EGT",
        endpoint="site_cleavage",
        units="binary",
        species="Homo sapiens",
        matrix="buffer",
        value=0,
        split="reference",
        enzyme="DPP4",
        bond=2,
    )
    m_unrep = replace(
        m_motif,
        measurement_id="m-unrep",
        chemistry="cyclic_disulfide",
    )

    preds = predict_cleavage_measurements(
        [m_thop1, m_motif, m_unrep], ["thop1-observed", "dpp4-qpisa", "dpp4-p1-pro-ala"]
    )
    by_key = {(p.measurement_id, p.model): p for p in preds}
    assert by_key[("m-ghypl6", "thop1-observed")].status == "scored"
    assert by_key[("m-ghypl6", "thop1-observed")].value == 0
    assert by_key[("m-motif-mod", "dpp4-qpisa")].status == "not_assessed"
    assert by_key[("m-motif-mod", "dpp4-p1-pro-ala")].status == "not_assessed"
    assert by_key[("m-unrep", "dpp4-qpisa")].status == "unsupported"
    assert by_key[("m-unrep", "dpp4-qpisa")].reason == "Unrepresented chemistry"

    # Mismatched backbone sequence in proforma:<...> fails cleanly instead of silently scoring.
    with pytest.raises(ValueError, match="contradicts measurement sequence"):
        resolve_cleavage_peptide("AAAAA", "proforma:GP[Hydroxyl]L")
    assert resolve_cleavage_peptide("RMYR", "acetylated_noncanonical_MetO2_pNA_chromogenic") is None

    report = evaluate_benchmark([m_thop1], [by_key[("m-ghypl6", "thop1-observed")]], evaluation="reproduction")
    assert report["groups"][0]["comparable_count"] == 1


def test_cleavage_batch_and_cli_proforma_workflows(capsys, tmp_path):
    ghypl6 = "GP[Hydroxyl]L" * 6
    main([
        "cleavage",
        "--proforma", ghypl6,
        "--model", "thop1-observed",
        "--model", "dpp4-qpisa",
        "--source-id", "knight1995-ghypl6",
        "--source-start", "4",
    ])
    report = json.loads(capsys.readouterr().out)
    by_model = {row["model"]: row for row in report["results"]}
    assert by_model["thop1-observed"]["substrate_observation"] == "no_cleavage_detected"
    assert by_model["thop1-observed"]["peptide"]["modifications"] == [
        [2, "Hydroxyl"], [5, "Hydroxyl"], [8, "Hydroxyl"],
        [11, "Hydroxyl"], [14, "Hydroxyl"], [17, "Hydroxyl"],
    ]
    assert by_model["thop1-observed"]["peptide"]["source_sequence_name"] == "knight1995-ghypl6"
    assert by_model["thop1-observed"]["peptide"]["source_start"] == 4
    assert by_model["dpp4-qpisa"]["unsupported_reason"]
    assert by_model["dpp4-qpisa"]["sites"] == []

    # Invalid CLI option combinations fail with exit code 2.
    for bad_args in (
        ["cleavage", "--proforma", "GP[Hydroxyl]L", "--sequence", "GPL"],
        ["cleavage", "--proforma", "GP[Hydroxyl]L", "--n-term", "free"],
        ["cleavage", "--proforma", "GP[Hydroxyl]L", "--c-term", "free"],
        ["cleavage", "--proforma", "GP[Hydroxyl]L", "--list-models"],
    ):
        with pytest.raises(SystemExit) as exc:
            main(bad_args)
        assert exc.value.code == 2

    # Batch workflow supports proforma inputs and round-trips losslessly.
    batch = predict_cleavage_batch(
        inputs=[dict(id="ghypl6", scope="construct", proforma=ghypl6)],
        scenarios=[dict(
            id="cytosol", context="tumor", compartments=["cytosol"],
            models=["thop1-observed", "tpp2-tripeptidyl"],
        )],
        raise_on_error=True,
    )
    statuses = {row["model"]: row["status"] for row in batch["assessments"]}
    assert statuses == {"thop1-observed": "assessed", "tpp2-tripeptidyl": "unsupported"}
    out = tmp_path / "proforma_batch.json"
    write_cleavage_batch(batch, out)
    assert load_cleavage_batch(out) == batch


def test_substrate_reference_distinguishes_attachments():
    from mhctools.substrate_reference import chemical_form_key

    thop1 = get_cleavage_model("thop1-observed")
    unattached = PeptideInput("GPLGPL")
    attached = PeptideInput("GPLGPL", attachments=(("C-term", "PEG"),))
    assert chemical_form_key(unattached) != chemical_form_key(attached)
    with pytest.raises(ValueError, match="attachments"):
        thop1.predict(attached)


def test_hitlist_token_splitting_and_cv_localized_edge_cases():
    from mhctools.proforma import parse_hitlist_peptidoform, split_hitlist_tokens

    assert split_hitlist_tokens(",") == []
    assert split_hitlist_tokens("OX:M5;,") == ["OX:M5"]
    assert split_hitlist_tokens("S2:PHOS,S5") == ["S2:PHOS", "S5"]
    assert split_hitlist_tokens("UNIMOD:35,M5") == ["UNIMOD:35", "M5"]
    assert split_hitlist_tokens("UNIMOD:35:M5,M7") == ["UNIMOD:35:M5", "UNIMOD:35:M7"]

    trailing = parse_hitlist_peptidoform("SIINMFEKL", "OX:M5;,")
    assert trailing.modifications == ((5, "Oxidation"),)

    cv_localized = parse_hitlist_peptidoform("SIINMFEKL", "UNIMOD:35:M5")
    assert cv_localized.modifications == ((5, "Oxidation"),)
    assert cv_localized.unlocalized_modifications == ()

    cv_multi = parse_hitlist_peptidoform("SIINMFMKL", "UNIMOD:35:M5,M7")
    assert cv_multi.modifications == ((5, "Oxidation"), (7, "Oxidation"))
    assert cv_multi.unlocalized_modifications == ()
