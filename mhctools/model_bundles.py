"""Immutable releases of reference corpora and external predictor data.

Each manifest is consumed directly by datacache for online installation,
offline import and verification. The files are data, never imported or
deserialized by the installer.
"""

from dataclasses import dataclass
import hashlib
import json


@dataclass(frozen=True, slots=True)
class ModelBundle:
    """One atomic release, including all required companion files."""

    model: str
    revision: str
    assets: dict
    reference_env: str = ""
    # Sequence identity after normalization, valid only for the exact verified bytes.
    reference_sha256: str = ""

    @property
    def size(self):
        return sum(asset["size"] for asset in self.assets.values())

    @property
    def weights_sha256(self):
        """Identify a verified set of weights and companion files independently of URLs."""
        if self.reference_env:
            return ""
        hashes = {name: asset["sha256"] for name, asset in self.assets.items()}
        encoded = json.dumps(hashes, sort_keys=True, separators=(",", ":")).encode()
        return hashlib.sha256(encoded).hexdigest()


def release_files(base, *files):
    """Map relative paths, byte counts and SHA-256 pins to datacache assets."""
    return {name: dict(url=f"{base}/{name}", size=size, sha256=digest)
            for name, size, digest in files}


GITHUB = "https://raw.githubusercontent.com"
IEDB = "0126b82b1b4c0d44b6e3f5559c43e6022b8cdbd3"
MHCPRIME = "ec46830290a72d55875292e8c7f56e29c2d21145"
HLAIIPRED = "abe39f4fb0738faa7fd7bf0c8ae33c836aba2139"
PREPIBIND = "7fe14ea7385f17156991e827b46347b383c3556e"

BUNDLES = {
    "iedb-foreignness": ModelBundle(
        "NeoantigenEditing IEDB (2022-01)", IEDB,
        release_files(
            f"{GITHUB}/LukszaLab/NeoantigenEditing/{IEDB}/data",
            ("iedb.fasta", 403207, "972e2fef007c1d537e693ecbbe9efe6ce81076580a3c67cdd67eaff53184bd35")),
        reference_env="MHCTOOLS_IEDB_EPITOPES_FASTA",
        reference_sha256="503eedb3ea7217b25cfa96a018bad41ca79de5ddcc02a8e054884f6720477c08"),
    "self-dissimilarity": ModelBundle(
        "Human GRCh38 all translations", "ensembl-115",
        release_files(
            "https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep",
            ("Homo_sapiens.GRCh38.pep.all.fa.gz", 19621018,
             "7991ab37d09986eefdb5c77032b15370ab0e99918b78f235f3230c0302851c96")),
        reference_env="MHCTOOLS_SELF_PROTEOME_FASTA",
        reference_sha256="03bf51b37cb7e1bde0c962867522be2ee2956b628ff3052c4376a884dd6908b0"),
    "mhcprime": ModelBundle(
        "mhcprime_base", MHCPRIME,
        release_files(
            f"{GITHUB}/ntranoslab/MHCPrime/{MHCPRIME}/src/mhcprime",
            ("checkpoints/mhcprime_base/model_final.pt", 103113322,
             "917214b9e5dfe0d0588c82caf3d88cf0fafbb6862367972e18465362140aa3f2"),
            ("data/mhc_pseudo_seqs.py", 473849,
             "ac6284c58314ef6e5a94ef211117136eeb41ede099d2270dab1a0dbb7f6464ea"),
            ("data/mhcprime_global_background_scores.npz", 62003,
             "91bf57a91ba11db4f3c1cb2964a55fe9ed0cc2b00c62758476472e6a8d5a50eb"),
            ("data/processed_feature_table.csv", 25313,
             "28fd3ebddad8b593f12c72189ae4f7c9e03779a7f04ec02fcafc1bef3f5b2eb8"))),
    "hlaiipred": ModelBundle(
        "HLAIIPred epT_0 + epT_1", HLAIIPRED,
        release_files(
            f"{GITHUB}/pfizer-opensource/HLAIIPred/{HLAIIPRED}",
            ("models/config.yaml", 492,
             "ea33fe6570733e0100aaf8ecf1f0f895c9c9659c2204e67577dd929a64970883"),
            ("models/epT_0.pt", 4567792,
             "6201af1247d151060abf1324f9dc2903080d911faf669100e23f4b4d30b35d0f"),
            ("models/epT_1.pt", 4567792,
             "4171816508e08ea353b6ae6aadd2aecb39f8506fce1326edcd23c797d5e99e85"),
            ("mhcII/DRB_DPB_DQB_pseudosequence.fasta", 13728,
             "2163b8a1863c03d0c3e2a6a1ea802ea195780c1a06d13b26afc92cea1846b916"),
            ("mhcII/DRA_DPA_DQA_pseudosequence.fasta", 1266,
             "b06e53ecd76cb7541d8f1d551f800ae381e26f86dffc648ea8652a6e3a178814"))),
    "prepibind": ModelBundle(
        "PREpiBind research (FP32)", PREPIBIND,
        release_files(
            f"https://huggingface.co/daylight-00/prepibind/resolve/{PREPIBIND}",
            ("prepibind_ic50_1000_s42_f1.pt", 223302370,
             "e48e60f2fc11e941cae703c28af7937e0e4760422554ddd39fdc9ed69a3451fb"),
            ("prepibind_ic50_500_s128_f2.pt", 223302370,
             "f43be97abf25f1aead37c50620a1111e725c9650fafcb2f3241724b91ff539ad"),
            ("prepibind_ms_s128_f3.pt", 223301834,
             "b1f30d1f29e9a1077b39ab98f98c6458d1818caa0dffb8fecba5a461bbb06bb8"),
            ("prepibind_qualitative_s100_f0.pt", 223302574,
             "53f47f56ad9bb8632921bce1d094fbf404abf9d8aec0d0a4862c4cc4ff8d0574"))
        | release_files(
            "https://huggingface.co/daylight-00/esmc-300m-2024-12/resolve/b8bb1ad2583e1088e36b8cd1150bd4f7d03dbd52",
            ("esmc_300m_2024_12_v0_fp16.pth", 666097835,
             "d21625a44cefa098456acd6746bb38727ca42764fe6b74789cfaa9bc5373bf8b"))
        | release_files(
            "https://huggingface.co/datasets/daylight-00/prepibind-embeddings/resolve/"
            "e94fe6c542c242d69db64c087926a1e727bbffd5",
            ("emb_hla_esmc_small_0430.h5", 133104384,
             "6d1891a488fc1616d29e816e83b5ca44eeb152ed9a60df892710f20df6b9fa86"))),
}
