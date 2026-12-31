# Licensed under the Apache License, Version 2.0
"""Linux worker requirements for the default MHCTools adapters.

This module is data only. Reading the registry never locates executables,
imports frameworks, accepts licenses or starts an installer.
"""

from dataclasses import asdict, dataclass


DTU_PROGRAMS = {
    "netmhcpan": "netMHCpan", "netmhcpan28": "netMHCpan-2.8", "netmhcpan3": "netMHCpan-3.0",
    "netmhcpan4": "netMHCpan-4.0", "netmhcpan41": "netMHCpan-4.1", "netmhcpan42": "netMHCpan-4.2",
    "netmhciipan": "netMHCIIpan", "netmhciipan3": "netMHCIIpan-3.0",
    "netmhciipan4": "netMHCIIpan-4.0", "netmhciipan43": "netMHCIIpan-4.3",
    "netmhc": "netMHC", "netmhc3": "netMHC-3.4", "netmhc4": "netMHC-4.0",
    "netmhccons": "netMHCcons", "netmhcstabpan": "netMHCstabpan",
}


@dataclass(frozen=True, slots=True)
class RuntimeRequirements:
    """Installation inputs for one predictor.

    Parameters
    ----------
    compatibility_group : str
        Conservative grouping key for the default backend. Union the requirements
        of all members selected for an image. Keep distinct worker environments.
    pip_packages : tuple of str
        Host requirements, including MHCTools and any required extras.
    system_packages : tuple of str
        Additional Debian/Ubuntu packages for the container.
    model_download_commands : tuple of str
        Setup commands for separately distributed data. Commands containing
        --accept-license require prior authorization.
    manual_assets : tuple of str
        Assets the operator must supply, such as licensed binaries.
    worker_python_env : str
        Environment variable selecting an isolated interpreter, if required.
    worker_pip_packages : tuple of str
        Packages to install only in that interpreter.
    worker_python_version : str
        Tested Python series for the isolated worker.
    """

    compatibility_group: str
    pip_packages: tuple[str, ...] = ("mhctools",)
    system_packages: tuple[str, ...] = ()
    model_download_commands: tuple[str, ...] = ()
    manual_assets: tuple[str, ...] = ()
    worker_python_env: str = ""
    worker_pip_packages: tuple[str, ...] = ()
    worker_python_version: str = ""

    @property
    def requires_model_download(self) -> bool:
        """Whether a fresh host needs separately provisioned model assets."""
        return bool(self.model_download_commands or self.manual_assets)

    @property
    def requires_license_acceptance(self) -> bool:
        """Whether a listed fetch command requires a separate user acknowledgement."""
        return any("--accept-license" in cmd for cmd in self.model_download_commands)

    def to_dict(self) -> dict:
        """Return JSON-compatible installation metadata."""
        return {**asdict(self), "requires_model_download": self.requires_model_download,
                "requires_license_acceptance": self.requires_license_acceptance}


def build_runtime_registry() -> dict[str, RuntimeRequirements]:
    """Group aliases by the actual wrapper runtime, including native ports."""
    registry = {}

    def register(names, group, **options):
        runtime = RuntimeRequirements(group, **options)
        for name in names.split():
            if name in registry:
                raise ValueError(f"Duplicate runtime for {name}")
            registry[name] = runtime

    register("random tap-smm tap-smm-human tap-smm-mouse merops protease-assay-pwm "
             "itcell phagescout calis neoag-gbm cavaco weirdo", "builtin")
    for name in ("iedb-foreignness", "self-dissimilarity"):
        register(name, "builtin", model_download_commands=(f"mhctools fetch {name}",))
    # mhcseqs.load_catalog() is offline. A fresh worker needs both the package
    # and its prebuilt sequence data before it can resolve additional alleles.
    catalog = "mhcseqs data install catalog"
    for name, program in DTU_PROGRAMS.items():
        names = name
        if name in ("netmhcpan4", "netmhcpan41", "netmhcpan42", "netmhciipan4", "netmhciipan43"):
            names += f" {name}-ba {name}-el"
        if name == "netmhcpan41":
            names += " netmhcpan-iedb"
        if name == "netmhciipan43":
            names += " netmhciipan-iedb"
        if name == "netmhccons":
            names += " netmhccons-iedb"
        class_ii_pan = name in ("netmhciipan", "netmhciipan4", "netmhciipan43")
        register(names, "dtu_binary", system_packages=("tcsh", "gawk"), manual_assets=(program,),
                 pip_packages=("mhctools", "mhcseqs") if class_ii_pan else ("mhctools",),
                 model_download_commands=(catalog,) if class_ii_pan else ())
    register("netchop", "dtu_binary", system_packages=("tcsh", "gawk"), manual_assets=("netChop",))

    flurry = "mhcflurry-downloads fetch models_class1_presentation"
    register("mhcflurry mhcflurry-processing", "mhcflurry",
             pip_packages=("mhctools", "mhcflurry"), model_download_commands=(flurry,))
    register("mhcflurry-affinity", "mhcflurry", pip_packages=("mhctools", "mhcflurry"),
             model_download_commands=("mhcflurry-downloads fetch models_class1_pan",))
    register("class1-processing", "mhcflurry", model_download_commands=(flurry, "mhctools fetch deeptap"),
             system_packages=("git",))
    register("class1-presentation", "mhcflurry_dtu", system_packages=("tcsh", "gawk", "git"),
             model_download_commands=(flurry, "mhctools fetch deeptap"), manual_assets=("netMHCpan-4.2",))
    register("hlapollo", "hlapollo_onnx", system_packages=("libatlas-base-dev", "libgomp1"),
             manual_assets=("HLA-Apollo (Linux x86_64, upstream ONNX runtime)",))
    register("mixmhc2pred", "mixmhc2pred_binary", system_packages=("libgomp1",),
             manual_assets=("MixMHC2pred with PWMdef",))
    for name in ("mixmhcpred", "prime"):
        register(name, "mixmhcpred", system_packages=("bash", "mafft"),
                 manual_assets=("MixMHCpred",) if name == "mixmhcpred" else ("PRIME", "MixMHCpred"),
                 worker_python_env="MIXMHCPRED_PYTHON", worker_python_version="3.11",
                 worker_pip_packages=("numpy", "pandas<3", "scipy", "logomaker", "matplotlib"))
    register("smm smm-pmbec smm-iedb smm-pmbec-iedb", "iedb", manual_assets=("IEDB_MHCI_EXECUTABLE",))

    # Native ports run in the host. In particular Graph-pMHC does not import DGL,
    # and DeepTAP, AEGIS and SPEARMINT have no dependency on upstream training code.
    for names in ("bigmhc bigmhc-el bigmhc-im", "caphla caphla-el caphla-ba",
                  "deeptap", "graph-pmhc", "tlstab", "spearmint", "spearmint-stage2",
                  "deepmhciipro deepmhciipro-el deepmhciipro-ba deepmhciipro-epi"):
        name = names.split()[0]
        consent = " --accept-license" if name in ("bigmhc", "graph-pmhc", "tlstab") else ""
        git = name in ("bigmhc", "caphla", "deeptap", "graph-pmhc", "tlstab")
        register(names, "torch", pip_packages=("mhctools", "torch>=2"),
                 system_packages=("git",) if git else (),
                 model_download_commands=(f"mhctools fetch {name}{consent}",))
    register("aegis", "torch", pip_packages=("mhctools", "torch>=2", "mhcseqs"),
             model_download_commands=("mhctools fetch aegis", catalog))
    for names in ("mhcprime", "hlaiipred", "prepibind prepibind-ms prepibind-ic50-500 prepibind-ic50-1000"):
        name = names.split()[0]
        register(names, "torch", pip_packages=(f"mhctools[{name}]",),
                 model_download_commands=(f"mhctools fetch {name} --runtime",))
    for name in ("eramer", "deepimmuno", "nettcr"):
        consent = " --accept-license" if name == "nettcr" else ""
        register(name, "numpy", system_packages=("git",),
                 model_download_commands=(f"mhctools fetch {name}{consent}",))
    for names, variable in (("netcleave netcleave-i netcleave-ii", "NETCLEAVE_PYTHON"),
                            ("tlimmuno2", "TLIMMUNO2_PYTHON")):
        register(names, "tensorflow", system_packages=("git",),
                 model_download_commands=(f"mhctools fetch {names.split()[0]} --accept-license",),
                 worker_python_env=variable, worker_python_version="3.11",
                 worker_pip_packages=("tensorflow==2.17.0", "tf-keras==2.17.0", "numpy<2",
                                      "pandas<3", "pyarrow<26", "scikit-learn", "biopython", "matplotlib"))
    register("cleavenet", "cleavenet", system_packages=("git",),
             model_download_commands=("mhctools fetch cleavenet",),
             worker_python_env="CLEAVENET_PYTHON", worker_python_version="3.11",
             worker_pip_packages=("tensorflow==2.18.0", "pandas==2.2.3", "jellyfish==1.1.3",
                                  "scikit-learn==1.6.1", "logomaker==0.8.6", "scipy==1.15.1",
                                  "seaborn==0.13.2", "matplotlib==3.10.0", "tqdm==4.67.1"))
    register("pepsickle", "pepsickle", worker_python_env="PEPSICKLE_PYTHON",
             worker_python_version="3.11", worker_pip_packages=("pepsickle==0.1.3",))
    register("tulip", "tulip", system_packages=("git",), model_download_commands=("mhctools fetch tulip",),
             worker_python_env="TULIP_PYTHON", worker_python_version="3.11",
             worker_pip_packages=("torch", "transformers==4.32.1", "scikit-learn", "pandas", "numpy"))
    register("mixtcrpred", "torch_lightning", pip_packages=("mhctools[mixtcrpred]",),
             system_packages=("git",), model_download_commands=("mhctools fetch mixtcrpred --accept-license",))
    register("repitope", "repitope", manual_assets=("Repitope Docker image or precomputed scores",))
    register("peptiverse peptiverse-cpp", "peptiverse", worker_python_env="PEPTIVERSE_PYTHON",
             worker_python_version="3.11", manual_assets=("PEPTIVERSE_HOME", "PEPTIVERSE_ESM_HOME"),
             worker_pip_packages=("torch>=2.1", "transformers==4.46.0", "lightning==2.5.5",
                                  "xgboost", "scikit-learn==1.7.2", "joblib", "mapie", "pandas",
                                  "SmilesPE", "rdkit"))
    register("plifepred2", "plifepred2", worker_python_env="PLIFEPRED2_PYTHON",
             worker_python_version="3.11", worker_pip_packages=("plifepred2==1.1.0",))
    register("tesla neoantigen-fitness", "composite",
             manual_assets=("Configured binding and stability predictors",),
             model_download_commands=("mhctools fetch iedb-foreignness",))
    return registry


RUNTIMES = build_runtime_registry()
