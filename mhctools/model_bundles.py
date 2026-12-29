"""Immutable releases of reference corpora and external predictor data.

Each manifest is consumed directly by datacache for online installation,
offline import and verification. The installer never imports upstream source or
deserializes model weights. Only the inference subprocess runs those modules.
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
DEEPMHCIIPRO = "1.0.2"
AEGIS_ZENODO = "8210867"
SPEARMINT_S3 = "93e8e3e640e49e5a373f0dc432b122df19e4b969"
SPEARMINT_S2 = "d3bad29b1e2e9f4313b2187dfa215a748565a58e"
SPEARMINT_REPO = "d548dee9b04dd0e3a9d7a50a593d2c030e31d2a5"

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
    "deepmhciipro": ModelBundle(
        "DeepMHCIIpro v1.0.2", DEEPMHCIIPRO,
        release_files(
            f"https://github.com/ZhuLab-Fudan/DeepMHCIIpro/releases/download/v{DEEPMHCIIPRO}",
            (f"deepmhcpro-{DEEPMHCIIPRO}-py3-none-any.whl", 151076576,
             "ef6dd8f23fdb2ac7dc10d84ded0402c5525da3512056db50d52af4aa29840ec8"))),
    "aegis": ModelBundle(
        "AEGIS (Zenodo 8210867)", f"zenodo-{AEGIS_ZENODO}",
        {
            "aegis_models.tar.gz": dict(
                url=f"https://zenodo.org/api/records/{AEGIS_ZENODO}/files/aegis_models.tar.gz/content",
                size=518976175,
                sha256="f8dc6bb9ccce1dfdc62febfeab3f5934bff380f98ff7a7d22f9d205bf8cf3fe3",
            ),
        }),
    "spearmint": ModelBundle(
        "SPEARMINT Stage 3 (dkarthikeyan1/spearmint)", SPEARMINT_S3,
        release_files(
            f"https://huggingface.co/dkarthikeyan1/spearmint/resolve/{SPEARMINT_S3}",
            ("config.json", 672,
             "bcfc39ca2b1a39a2f12b7c1fc8e63d6310e25f8b0d0d84640e499731539aba05"),
            ("model.safetensors", 3259432552,
             "5b842af0c8b41fdf7a0ab329fe2bc76b92de0bf559dcede1501493fdf68cff8f"))
        | {
            "2field_hla_consensus_seqs.csv": dict(
                url=f"{GITHUB}/pirl-unc/spearmint/{SPEARMINT_REPO}/refs/2field_hla_consensus_seqs.csv",
                size=3876460,
                sha256="8969927707689d83656eef7c0f1b59b295e80ee7b202d55ee9904aaa9d947eae",
            ),
            "LICENSE": dict(
                url=f"{GITHUB}/pirl-unc/spearmint/{SPEARMINT_REPO}/LICENSE",
                size=1080,
                sha256="143363bf827a3c587ec0469227ec3f9e4c6b43e726420f1b218f9610a59650f6",
            ),
        }),
    "spearmint-stage2": ModelBundle(
        "MINT Stage 2 Stability (dkarthikeyan1/mint-stage2-stability)", SPEARMINT_S2,
        release_files(
            f"https://huggingface.co/dkarthikeyan1/mint-stage2-stability/resolve/{SPEARMINT_S2}",
            ("config.json", 522,
             "ad86e1c03f7226c52b32032bd1c23e45a664277c63595b95893daaf651d0b8e6"),
            ("model.safetensors", 3256199112,
             "992a4e3c847fae2df934065c74855a6642f4753bdf40391e83c6f066f1fa7ebf"))
        | {
            "2field_hla_consensus_seqs.csv": dict(
                url=f"{GITHUB}/pirl-unc/spearmint/{SPEARMINT_REPO}/refs/2field_hla_consensus_seqs.csv",
                size=3876460,
                sha256="8969927707689d83656eef7c0f1b59b295e80ee7b202d55ee9904aaa9d947eae",
            ),
            "LICENSE": dict(
                url=f"{GITHUB}/pirl-unc/spearmint/{SPEARMINT_REPO}/LICENSE",
                size=1080,
                sha256="143363bf827a3c587ec0469227ec3f9e4c6b43e726420f1b218f9610a59650f6",
            ),
        }),
}


# Executable sources are acquired only on explicit request and pinned separately
# from weights. No training data or benchmark outputs enter a runtime.
PREPIBIND_SOURCE = "646390a5db6fb6081d500fbcb10740f5ea3c9917"
SOURCES = {
    "mhcprime": ModelBundle(
        "ntranoslab/MHCPrime", MHCPRIME,
        release_files(
            f"{GITHUB}/ntranoslab/MHCPrime/{MHCPRIME}",
            ("LICENSE", 1080,
             "f6fc6fc52970791f12eb0a01a6ea648daf65e751f192c61ed9b4a9612e9064e7"),
            ("src/mhcprime/__init__.py", 1802,
             "f3a3978dac87a1bfaa83b353a0be3cd8eaf27a225bff5222b311252563db2dac"),
            ("src/mhcprime/checkpointing.py", 7108,
             "5754ca3cf2b231dca0cca902ef471720693f01e71cc69bff0866ed1c317674ad"),
            ("src/mhcprime/conformer_block.py", 5237,
             "a120370cca8d47ac3e00391a07ef7b2d1adfeaa58be60fb601622e86a36485b3"),
            ("src/mhcprime/datasets.py", 791,
             "7de53dc9b365d7520ec7f638b10b500a628c942508f8b265ef6cda5a573a554e"),
            ("src/mhcprime/features.py", 16300,
             "dbc5ca9c6eb50ce0ada78a37c3ba0b1535aab2a9bfa8ffdc596effcab45dbf1c"),
            ("src/mhcprime/ffnn_and_activations.py", 9013,
             "35b65713f352470348fd03348b40d30e7ed10769b29325ea396301243ab14fce"),
            ("src/mhcprime/inference.py", 24624,
             "ea7cda289bb21422e34af0d45724d4c8c45a35d9c73bc260305ef6b91702198a"),
            ("src/mhcprime/losses.py", 1959,
             "8a676d01464bcf513f763ec162110eabd026d3741a7db6b953a2a1e84134a53b"),
            ("src/mhcprime/model.py", 26489,
             "2e28b891fa7343ae4e22020785415c89a9257dc5c08d9870ff79cea1a1cfeb7a"),
            ("src/mhcprime/model_utils.py", 12861,
             "fe93c4837364550dec9bcf374d247ace0e541c071de69de172c31e4ffbe76cd0"),
            ("src/mhcprime/preprocessing.py", 16069,
             "d770f14fa324131a95e47101b4dad560484291e9b0fa2ea35c1151d64012af7c"),
            ("src/mhcprime/ranking.py", 11760,
             "3e58cb7b2bf1e6676a24b9236da5afe81cb2eae734b6a88c79473167126153ed"),
            ("src/mhcprime/segment_embedder.py", 2401,
             "4d670872fc9bcb214813097f73791e1392f67b831a100dba8aada51af88c5e74"),
            ("src/mhcprime/sequence_embedders.py", 22758,
             "ecf0720605623fbe0d9f2c49c65e84eb073a6b3c3de805faa4e7f48ead3d95d6"),
            ("src/mhcprime/transformer_layer.py", 2706,
             "49978da4e745f1346f199cf3157bf7243329294be2820f449d63976f4007ead5"),
            ("src/mhcprime/utils.py", 3496,
             "1a2417f9f8db2b6a8f3148b4c7d47b0fdc2571bca64901ffd33b677f5c46d89b"))),
    "hlaiipred": ModelBundle(
        "pfizer-opensource/HLAIIPred", HLAIIPRED,
        release_files(
            f"{GITHUB}/pfizer-opensource/HLAIIPred/{HLAIIPRED}",
            ("LICENSE", 11357,
             "c71d239df91726fc519c6eb72d318ec65820627232b2f796219e87dcf35d0ab4"),
            ("hlapred/__init__.py", 154,
             "16fb6104e2efaafcd663ae8a36ce289f0e7021dbe9e501f94dd63e3dffb5eb81"),
            ("hlapred/dataset.py", 2678,
             "aa92225f7ca261d30764869e7a42e576c31d59252551de6e09338273ee7bb626"),
            ("hlapred/model_modules.py", 11889,
             "2ae258aa05737daf371cb6eac8972a423f9d7966bde4a39fc7a5041417021fe3"),
            ("hlapred/predict.py", 5389,
             "4bb864eb46bfe0bbbbf7f0d3c118dfe678d9fe5b3739a0571708944136feeb49"),
            ("hlapred/utils.py", 2784,
             "9a93355b3a50afa348bdf8d32f20151b22711b6b1c9d551b60becf8696f2e82b"))),
    "prepibind": ModelBundle(
        "daylight-00/PREpiBind", PREPIBIND_SOURCE,
        release_files(
            f"{GITHUB}/daylight-00/PREpiBind/{PREPIBIND_SOURCE}",
            ("LICENSE", 1075,
             "f50998fc7a616ed9734fb3c2980a577e77683bc7796fdc7ce9186514b1ea8002"),
            ("THIRD_PARTY_NOTICES.md", 7706,
             "7f94c64c6f75a9f7a1f37176456e891c645f5af0b53ecff2972ac79b771fed62"),
            ("configs/predict/config_demo.py", 1815,
             "50b019c2fd70b656698c1dd13d5cd69fbd9cdd7989913829f61a7f7486d558a1"),
            ("data/LICENSE.md", 1455,
             "074baeb9f030a5c08756dcb30f7d988c02e5f8c230532a7dbcdcae85b83f70a8"),
            ("data/mhc_mapping/HLA2_IMGT_MSA_idx_edit.csv", 37612,
             "9ab30a9ba34dc4cdf91263f541c5bb0a20a17083eaf911cbcd94673c4b2abe49"),
            ("prepibind/__init__.py", 444,
             "810a79e523ed30176636098a24c9dea82ed1d4a47be0ec8e612ca80449b44735"),
            ("prepibind/collate.py", 5778,
             "0e0fcb11e49add6b3df207ae0384e194b857ff6eb45ceb3fcfd9b20ce1f44801"),
            ("prepibind/dataprovider.py", 4563,
             "424b33dbda622fd12a1e60e0d9e29a4dfeb8630ded722fef789413319339fd7d"),
            ("prepibind/encoder.py", 9416,
             "7e870439383613f6d2338c70b6456b3c26b618663ee154c6eecd3cd57cb501e9"),
            ("prepibind/esmc/LICENSE-esm.md", 1095,
             "b63df9ca1dd96b3b21eec226b51b236d0bd152ac20eafc43aad46bf832b48d8a"),
            ("prepibind/esmc/__init__.py", 3129,
             "2eb838023770909bfe39c8fb5845927a198d4aac4e56da95d2f66858cb676a53"),
            ("prepibind/esmc/attention.py", 5874,
             "b940761a609cffb3f51618b99eb4ec775eddc4f96626039171e16732c055aeb8"),
            ("prepibind/esmc/blocks.py", 2996,
             "7eff2e2d8b6dbc76755cf2ff2d89a4721c98a84acff3050dca0304aadd52775d"),
            ("prepibind/esmc/model.py", 5127,
             "f43939bcfdad142534006348d9dc5f3271be3d1a3ea42bf8fcae902f8aedb745"),
            ("prepibind/esmc/regression_head.py", 878,
             "14598aeea5c6b335aa3a24baa7d70858967adf08e5ed9e4edfc0f24853072532"),
            ("prepibind/esmc/rotary.py", 6928,
             "54b60e848a7d3faad06366ca1e5373d77a68afc25f97cec7849bc34a87300ebb"),
            ("prepibind/esmc/tokenizer.py", 5039,
             "dcdc9acb277eb50ff74217e774d71ae6ec31e093e6d1f07eaedc056b3e407cb5"),
            ("prepibind/esmc/transformer_stack.py", 2620,
             "6312b25f60ffd2c3184634cbdca6c9fc9f58d9f1a29eaae7c5ac7305ed35e553"),
            ("prepibind/inference.py", 8195,
             "35bac18739475a75db0dc11de84809138b82d8a5db437bed5b1d5190b9388667"),
            ("prepibind/model.py", 6560,
             "d1b10519ae8088cb7840b2b8fbcb74fc03467b13d3fe8979a66918cb29809576"))),
}
