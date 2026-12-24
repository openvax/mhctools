
from mhctools import RandomBindingPredictor, __version__
from .common import eq_


alleles = [
    "HLA-A*02:01",
    "HLA-B*05:02"
]
predictor = RandomBindingPredictor(alleles)

fasta_dict = {
    "seq0": "SIINKFKEEL",
    "seq1": "AAAPPPLLLTTT",
}
def test_random_mhc_binding_predictions():
    df = predictor.predict_subsequences_dataframe(fasta_dict)
    print(df)
    # make sure we have predictions for all the alleles
    eq_(set(df.allele), set(alleles))
    # make sure all entries from the fasta dict are present
    eq_(set(df.source_sequence_name), set(fasta_dict.keys()))


def test_random_version_survives_peptide_and_protein_predictions():
    for frame in (predictor.predict_dataframe(["SIINFEKL"]),
                  predictor.predict_proteins_dataframe(fasta_dict)):
        assert set(frame.predictor_name) == {"random"}
        assert set(frame.predictor_version) == {__version__}


def test_default_peptide_lengths_are_not_shared_between_instances():
    first = RandomBindingPredictor()
    second = RandomBindingPredictor()

    first.default_peptide_lengths.append(13)

    assert first.default_peptide_lengths == [8, 9, 10, 11, 12, 13]
    assert second.default_peptide_lengths == [8, 9, 10, 11, 12]
    assert RandomBindingPredictor().default_peptide_lengths == [8, 9, 10, 11, 12]
