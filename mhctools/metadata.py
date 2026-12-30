# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Declarative input, flanking-context, length, and license metadata for predictors.

Downstream whole-proteome orchestrators (such as ``topiary``) need to know each
predictor's exact N/C flanking radius, peptide and precursor length limits,
minimum C-terminal flank requirements, allele dependence, and license tier
without hard-coding per-model rules or eagerly importing heavy PyTorch or
TensorFlow backends.

:func:`predictor_metadata` resolves a CLI name, predictor class, or live
predictor instance to an immutable :class:`PredictorMetadata` record.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import re
from typing import Any, Iterable

from .predictor_runtime import RUNTIMES, RuntimeRequirements

VALID_LICENSE_TIERS = ("builtin", "open", "academic", "dtu", "unlicensed")
VALID_MHC_CLASSES = ("I", "II", "both", "none")
PAN_FLANK_LENGTH = 3
NETMHCPAN42_PEPTIDE_ONLY = ("4.2a", "4.2b")


@dataclass(frozen=True)
class PredictorMetadata:
    """Declarative input/context/licensing contract for one mhctools predictor.

    Parameters
    ----------
    name : str
        Canonical lowercase CLI or class identifier.
    flank_radius_n : int, default 0
        Number of upstream N-terminal flanking residues consumed by the model.
    flank_radius_c : int, default 0
        Number of downstream C-terminal flanking residues consumed by the model.
    min_peptide_length : int or None, default None
        Shortest mature peptide supported (``None`` if unbounded).
    max_peptide_length : int or None, default None
        Longest mature peptide supported (``None`` if unbounded).
    max_precursor_length : int or None, default None
        Hard upper bound on ``len(n_flank_overhang + peptide)`` for N-extended
        precursor models such as DeepTAP (17), ERAMER (16), and TAPSMM (16).
    min_c_flank_length : int, default 0
        Minimum downstream C-terminal flank residues required to score C-term
        cleavage (e.g. ``3`` for Pepsickle C-term modes and NetCleave, ``4``
        for MEROPS P4-P4' PWMs).
    is_allele_dependent : bool, default True
        Whether predictions depend on an MHC allele.
    mhc_class : {"I", "II", "both", "none"}, default "I"
        Target MHC pathway class.
    license_tier : {"builtin", "open", "academic", "dtu", "unlicensed"}, default "open"
        Upstream licensing tier matching ``docs/licensing.md``.
    alanine_pad_flanks : bool, default False
        Whether the predictor fills missing positions in short flanks with A.
    """

    name: str
    flank_radius_n: int = 0
    flank_radius_c: int = 0
    min_peptide_length: int | None = None
    max_peptide_length: int | None = None
    max_precursor_length: int | None = None
    min_c_flank_length: int = 0
    is_allele_dependent: bool = True
    mhc_class: str = "I"
    license_tier: str = "open"
    alanine_pad_flanks: bool = False

    def __post_init__(self) -> None:
        if not self.name or not isinstance(self.name, str):
            raise ValueError(f"name must be a non-empty string, got {self.name!r}")
        if not isinstance(self.alanine_pad_flanks, bool):
            raise TypeError("alanine_pad_flanks must be a bool")
        for attr in ("flank_radius_n", "flank_radius_c", "min_c_flank_length"):
            val = getattr(self, attr)
            if isinstance(val, bool) or not isinstance(val, int) or val < 0:
                raise ValueError(f"{attr} must be an int >= 0, got {val!r}")
        for attr in ("min_peptide_length", "max_peptide_length", "max_precursor_length"):
            val = getattr(self, attr)
            if val is not None and (isinstance(val, bool) or not isinstance(val, int) or val < 1):
                raise ValueError(f"{attr} must be None or an int >= 1, got {val!r}")
        if (self.min_peptide_length is not None
                and self.max_peptide_length is not None
                and self.min_peptide_length > self.max_peptide_length):
            raise ValueError(
                f"min_peptide_length ({self.min_peptide_length}) > "
                f"max_peptide_length ({self.max_peptide_length})"
            )
        if self.mhc_class not in VALID_MHC_CLASSES:
            raise ValueError(
                f"mhc_class must be one of {VALID_MHC_CLASSES}, got {self.mhc_class!r}"
            )
        if self.license_tier not in VALID_LICENSE_TIERS:
            raise ValueError(
                f"license_tier must be one of {VALID_LICENSE_TIERS}, got {self.license_tier!r}"
            )

    @property
    def uses_flanking_sequences(self) -> bool:
        """Whether the model consumes any N- or C-terminal flanking context."""
        return self.flank_radius_n > 0 or self.flank_radius_c > 0

    @property
    def is_open_source(self) -> bool:
        """Whether upstream code/weights are built-in or open-source."""
        return self.license_tier in ("builtin", "open")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["uses_flanking_sequences"] = self.uses_flanking_sequences
        data["is_open_source"] = self.is_open_source
        return data


def _register(
        registry: dict[str, PredictorMetadata],
        aliases: dict[str, str],
        meta: PredictorMetadata,
        *,
        cli_names: tuple[str, ...] = (),
        class_names: tuple[str, ...] = ()) -> None:
    registry[meta.name] = meta
    for alias in (meta.name, *cli_names, *class_names):
        aliases[alias] = meta.name
        aliases[alias.lower()] = meta.name


def _build_metadata_registry() -> tuple[dict[str, PredictorMetadata], dict[str, str]]:
    reg: dict[str, PredictorMetadata] = {}
    aliases: dict[str, str] = {}

    # --- Class I MHC binding / presentation ---
    for cli_name, cls_name in (
        ("netmhcpan", "NetMHCpan"),
        ("netmhcpan4", "NetMHCpan4"),
        ("netmhcpan4-ba", "NetMHCpan4_BA"),
        ("netmhcpan4-el", "NetMHCpan4_EL"),
        ("netmhcpan41", "NetMHCpan41"),
        ("netmhcpan41-ba", "NetMHCpan41_BA"),
        ("netmhcpan41-el", "NetMHCpan41_EL"),
        ("netmhcpan42", "NetMHCpan42"),
        ("netmhcpan42-ba", "NetMHCpan42_BA"),
        ("netmhcpan42-el", "NetMHCpan42_EL"),
        ("netmhcpan3", "NetMHCpan3"),
        ("netmhcpan28", "NetMHCpan28"),
        ("netmhcpan-iedb", "IedbNetMHCpan"),
    ):
        radius = PAN_FLANK_LENGTH if cli_name.partition("-")[0] == "netmhcpan42" else 0
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                flank_radius_n=radius,
                flank_radius_c=radius,
                alanine_pad_flanks=bool(radius),
                min_peptide_length=8,
                max_peptide_length=15,
                is_allele_dependent=True,
                mhc_class="I",
                license_tier="dtu",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )

    for cli_name, cls_name, max_len in (
        ("netmhc", "NetMHC", 14),
        ("netmhc3", "NetMHC3", 14),
        ("netmhc4", "NetMHC4", 14),
        ("netmhccons", "NetMHCcons", 14),
        ("netmhccons-iedb", "IedbNetMHCcons", 14),
        ("netmhcstabpan", "NetMHCstabpan", 14),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=8,
                max_peptide_length=max_len,
                is_allele_dependent=True,
                mhc_class="I",
                license_tier="dtu",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )

    _register(
        reg, aliases,
        PredictorMetadata(
            name="mhcflurry",
            flank_radius_n=15,
            flank_radius_c=15,
            min_peptide_length=8,
            max_peptide_length=15,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("mhcflurry",),
        class_names=("MHCflurry",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mhcflurry-affinity",
            min_peptide_length=8,
            max_peptide_length=15,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("mhcflurry-affinity",),
        class_names=("MHCflurry_Affinity",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="class1-presentation",
            flank_radius_n=15,
            flank_radius_c=15,
            min_peptide_length=8,
            max_peptide_length=15,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="dtu",
        ),
        cli_names=("class1-presentation",),
        class_names=("Class1Presentation",),
    )
    for cli_name, cls_name in (
        ("bigmhc", "BigMHC"),
        ("bigmhc-el", "BigMHC_EL"),
        ("bigmhc-im", "BigMHC_IM"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=8,
                max_peptide_length=None,
                is_allele_dependent=True,
                mhc_class="I",
                license_tier="academic",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    for cli_name, cls_name in (
        ("caphla", "CapHLA"),
        ("caphla-el", "CapHLA_EL"),
        ("caphla-ba", "CapHLA_BA"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=7,
                max_peptide_length=25,
                is_allele_dependent=True,
                mhc_class="both",
                license_tier="open",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="hlapollo",
            flank_radius_n=10,
            flank_radius_c=10,
            min_peptide_length=8,
            max_peptide_length=12,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="academic",
        ),
        cli_names=("hlapollo",),
        class_names=("HLApollo",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mixmhcpred",
            min_peptide_length=8,
            max_peptide_length=14,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="academic",
        ),
        cli_names=("mixmhcpred",),
        class_names=("MixMHCpred",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mhcprime",
            min_peptide_length=8,
            max_peptide_length=14,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("mhcprime",),
        class_names=("MHCPrime",),
    )
    for cli_name, cls_name in (
        ("spearmint", "SPEARMINT"),
        ("spearmint-stage2", "SPEARMINT_Stage2"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=8,
                max_peptide_length=15,
                is_allele_dependent=True,
                mhc_class="I",
                license_tier="open",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="tlstab",
            min_peptide_length=8,
            max_peptide_length=15,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="unlicensed",
        ),
        cli_names=("tlstab",),
        class_names=("TLStab",),
    )
    for cli_name, cls_name, tier in (
        ("smm", "SMM", "open"),
        ("smm-pmbec", "SMMPMBEC", "open"),
        ("smm-iedb", "IedbSMM", "dtu"),
        ("smm-pmbec-iedb", "IedbSMM_PMBEC", "dtu"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=8,
                max_peptide_length=11,
                is_allele_dependent=True,
                mhc_class="I",
                license_tier=tier,
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="random",
            min_peptide_length=1,
            max_peptide_length=None,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="builtin",
        ),
        cli_names=("random",),
        class_names=("RandomBindingPredictor",),
    )

    # --- Class II MHC binding / presentation ---
    for cli_name, cls_name in (
        ("netmhciipan", "NetMHCIIpan"),
        ("netmhciipan3", "NetMHCIIpan3"),
        ("netmhciipan4", "NetMHCIIpan4"),
        ("netmhciipan4-ba", "NetMHCIIpan4_BA"),
        ("netmhciipan4-el", "NetMHCIIpan4_EL"),
        ("netmhciipan43", "NetMHCIIpan43"),
        ("netmhciipan43-ba", "NetMHCIIpan43_BA"),
        ("netmhciipan43-el", "NetMHCIIpan43_EL"),
        ("netmhciipan-iedb", "IedbNetMHCIIpan"),
    ):
        radius = PAN_FLANK_LENGTH if cli_name.partition("-")[0] == "netmhciipan43" else 0
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                flank_radius_n=radius,
                flank_radius_c=radius,
                alanine_pad_flanks=bool(radius),
                min_peptide_length=9,
                max_peptide_length=None,
                is_allele_dependent=True,
                mhc_class="II",
                license_tier="dtu",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    for cli_name, cls_name in (
        ("deepmhciipro", "DeepMHCIIpro"),
        ("deepmhciipro-el", "DeepMHCIIpro_EL"),
        ("deepmhciipro-ba", "DeepMHCIIpro_BA"),
        ("deepmhciipro-epi", "DeepMHCIIpro_Epi"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                flank_radius_n=3,
                flank_radius_c=3,
                min_peptide_length=9,
                max_peptide_length=21,
                is_allele_dependent=True,
                mhc_class="II",
                license_tier="open",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="graph-pmhc",
            flank_radius_n=5,
            flank_radius_c=5,
            min_peptide_length=9,
            max_peptide_length=30,
            is_allele_dependent=True,
            mhc_class="II",
            license_tier="academic",
        ),
        cli_names=("graph-pmhc",),
        class_names=("GraphPMHC",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="aegis",
            min_peptide_length=9,
            max_peptide_length=33,
            is_allele_dependent=True,
            mhc_class="II",
            license_tier="open",
        ),
        cli_names=("aegis",),
        class_names=("AEGIS",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mixmhc2pred",
            flank_radius_n=3,
            flank_radius_c=3,
            min_peptide_length=12,
            max_peptide_length=21,
            is_allele_dependent=True,
            mhc_class="II",
            license_tier="academic",
        ),
        cli_names=("mixmhc2pred",),
        class_names=("MixMHC2pred",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="hlaiipred",
            min_peptide_length=8,
            max_peptide_length=30,
            is_allele_dependent=True,
            mhc_class="II",
            license_tier="open",
        ),
        cli_names=("hlaiipred",),
        class_names=("HLAIIPred",),
    )
    for cli_name, cls_names in (
        ("prepibind", ("PREpiBind",)),
        ("prepibind-ms", ("prepibind_ms",)),
        ("prepibind-ic50-500", ("prepibind_ic50_500",)),
        ("prepibind-ic50-1000", ("prepibind_ic50_1000",)),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                min_peptide_length=15,
                max_peptide_length=15,
                is_allele_dependent=True,
                mhc_class="II",
                license_tier="open",
            ),
            cli_names=(cli_name,),
            class_names=cls_names,
        )

    # --- Antigen processing & cleavage (allele-independent) ---
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mhcflurry-processing",
            flank_radius_n=15,
            flank_radius_c=15,
            min_peptide_length=8,
            max_peptide_length=15,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("mhcflurry-processing",),
        class_names=("MHCflurry_Processing",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="class1-processing",
            flank_radius_n=15,
            flank_radius_c=15,
            min_peptide_length=8,
            max_peptide_length=15,
            max_precursor_length=17,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="builtin",
        ),
        cli_names=("class1-processing",),
        class_names=("Class1Processing", "Class1ProcessingPredictor"),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="pepsickle",
            flank_radius_n=8,
            flank_radius_c=8,
            min_peptide_length=1,
            max_peptide_length=None,
            min_c_flank_length=3,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("pepsickle",),
        class_names=("Pepsickle", "PepsickleCleavage"),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="netchop",
            flank_radius_n=9,
            flank_radius_c=9,
            min_peptide_length=1,
            max_peptide_length=None,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="dtu",
        ),
        cli_names=("netchop",),
        class_names=("NetChop",),
    )
    for cli_name, cls_name, mhc_class in (
        ("netcleave", "NetCleave", "I"),
        ("netcleave-i", "NetCleave_I", "I"),
        ("netcleave-ii", "NetCleave_II", "II"),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                flank_radius_n=0,
                flank_radius_c=3,
                min_peptide_length=4,
                max_peptide_length=None,
                min_c_flank_length=3,
                is_allele_dependent=False,
                mhc_class=mhc_class,
                license_tier="unlicensed",
            ),
            cli_names=(cli_name,),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="deeptap",
            flank_radius_n=4,
            flank_radius_c=0,
            min_peptide_length=1,
            max_peptide_length=17,
            max_precursor_length=17,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("deeptap",),
        class_names=("DeepTAP",),
    )
    # Topiary's proteome planner uses species-first identifiers for these two records.
    for cli_name, cls_name, planning_names in (
        ("tap-smm", "TAPSMM", ()),
        ("tap-smm-human", "HumanTAPSMM", ("human-tapsmm",)),
        ("tap-smm-mouse", "MouseTAPSMM", ("mouse-tapsmm",)),
    ):
        _register(
            reg, aliases,
            PredictorMetadata(
                name=cli_name,
                flank_radius_n=4,
                flank_radius_c=0,
                min_peptide_length=4,
                max_peptide_length=16,
                max_precursor_length=16,
                is_allele_dependent=False,
                mhc_class="I",
                license_tier="builtin",
            ),
            cli_names=(cli_name, *planning_names),
            class_names=(cls_name,),
        )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="eramer",
            flank_radius_n=4,
            flank_radius_c=0,
            min_peptide_length=8,
            max_peptide_length=16,
            max_precursor_length=16,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("eramer",),
        class_names=("ERAMER", "ERAMERCleavage"),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="merops",
            flank_radius_n=4,
            flank_radius_c=4,
            min_peptide_length=2,
            max_peptide_length=None,
            min_c_flank_length=4,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        class_names=("MEROPSCleavage",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="protease-assay-pwm",
            flank_radius_n=4,
            flank_radius_c=4,
            min_peptide_length=2,
            max_peptide_length=None,
            min_c_flank_length=4,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        class_names=("ProteaseAssayPWM",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="itcell",
            flank_radius_n=4,
            flank_radius_c=4,
            min_peptide_length=2,
            max_peptide_length=None,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        class_names=("ITCellCleavage",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="phagescout",
            flank_radius_n=4,
            flank_radius_c=4,
            min_peptide_length=2,
            max_peptide_length=None,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        class_names=("PhageScout",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="cleavenet",
            flank_radius_n=0,
            flank_radius_c=0,
            min_peptide_length=1,
            max_peptide_length=10,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        class_names=("CleaveNet",),
    )

    # --- Foreignness & immunogenicity ---
    _register(
        reg, aliases,
        PredictorMetadata(
            name="weirdo",
            min_peptide_length=8,
            max_peptide_length=11,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        cli_names=("weirdo",),
        class_names=("WEIRDO",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="iedb-foreignness",
            min_peptide_length=8,
            max_peptide_length=11,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="builtin",
        ),
        class_names=("IEDBForeignness",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="self-dissimilarity",
            min_peptide_length=8,
            max_peptide_length=14,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="builtin",
        ),
        class_names=("SelfDissimilarity",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="calis",
            min_peptide_length=1,
            max_peptide_length=None,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="builtin",
        ),
        cli_names=("calis",),
        class_names=("Calis",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="neoag-gbm",
            min_peptide_length=8,
            max_peptide_length=11,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        class_names=("NeoAgGBM",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="tesla",
            min_peptide_length=8,
            max_peptide_length=12,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="builtin",
        ),
        class_names=("TESLAClassifier",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="neoantigen-fitness",
            min_peptide_length=8,
            max_peptide_length=12,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="builtin",
        ),
        class_names=("NeoantigenFitness",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="repitope",
            min_peptide_length=8,
            max_peptide_length=11,
            is_allele_dependent=False,
            mhc_class="I",
            license_tier="open",
        ),
        class_names=("Repitope",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="prime",
            min_peptide_length=8,
            max_peptide_length=14,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="academic",
        ),
        cli_names=("prime",),
        class_names=("PRIME",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="deepimmuno",
            min_peptide_length=9,
            max_peptide_length=10,
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="open",
        ),
        cli_names=("deepimmuno",),
        class_names=("DeepImmuno",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="tlimmuno2",
            min_peptide_length=9,
            max_peptide_length=None,
            is_allele_dependent=True,
            mhc_class="II",
            license_tier="unlicensed",
        ),
        cli_names=("tlimmuno2",),
        class_names=("TLimmuno2",),
    )

    # --- TCR & Peptide PK / uptake ---
    _register(
        reg, aliases,
        PredictorMetadata(
            name="nettcr",
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="academic",
        ),
        class_names=("NetTCR",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="tulip",
            is_allele_dependent=True,
            mhc_class="I",
            license_tier="open",
        ),
        class_names=("Tulip",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="mixtcrpred",
            is_allele_dependent=True,
            mhc_class="both",
            license_tier="academic",
        ),
        class_names=("MixTCRpred",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="cavaco",
            min_peptide_length=1,
            max_peptide_length=None,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        cli_names=("cavaco",),
        class_names=("CavacoHalfLife",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="peptiverse",
            min_peptide_length=1,
            max_peptide_length=1020,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        cli_names=("peptiverse",),
        class_names=("PeptiVerse",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="peptiverse-cpp",
            min_peptide_length=1,
            max_peptide_length=1020,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        cli_names=("peptiverse-cpp",),
        class_names=("PeptiVerseCPP",),
    )
    _register(
        reg, aliases,
        PredictorMetadata(
            name="plifepred2",
            min_peptide_length=12,
            max_peptide_length=100,
            is_allele_dependent=False,
            mhc_class="none",
            license_tier="open",
        ),
        cli_names=("plifepred2",),
        class_names=("PlifePred2",),
    )

    return reg, aliases


_METADATA_BY_NAME, _METADATA_ALIASES = _build_metadata_registry()


def pan_release(name: str) -> tuple[str, str | None]:
    """Split a versioned DTU launcher spec into its registry key and exact command.

    Ordinary predictor names pass through unchanged. Only the registered
    wrapper selects the mode. The patch letter and build belong to the command.
    """
    # Expand only lettered 4.x builds. Bare names like netmhcpan42 keep
    # their existing registry defaults and --predictor-path behavior.
    token = re.sub(r"^(netmhcpan|netmhciipan)_?4_?([0-9])(?=[a-z])",
                   r"\1-4.\2", name.lower())
    match = re.fullmatch(
        r"(netmhcpan|netmhciipan)-([0-9])\.([0-9])([a-z](?:-static)?)?(-ba|-el)?",
        token)
    if not match:
        return name, None
    family, major, minor, build, mode = match.groups("")
    if build and major != "4":
        return name, None
    suffix = major if minor == "0" else major + minor
    if family == "netmhciipan" and suffix in ("31", "32"):
        suffix = "3"
    tool = "netMHCpan" if family == "netmhcpan" else "netMHCIIpan"
    return family + suffix + mode, f"{tool}-{major}.{minor}{build}"


def pan_spec(name: str) -> tuple[str, str | None, bool]:
    """Resolve the wrapper, pinned launcher and context policy for a CLI token."""
    base = re.sub(r"(-no-flank|_no_flank)$", "", name, flags=re.I)
    token = re.sub(r"_(ba|el)$", r"-\1", base.lower()) if base != name else base
    key, launcher = pan_release(token)
    if base != name:
        if key.lower().partition("-")[0] not in ("netmhcpan42", "netmhciipan43"):
            return name, None, True
        return key.lower(), launcher, False
    return key, launcher, True


def list_predictor_metadata() -> dict[str, PredictorMetadata]:
    """Return a copy of all registered :class:`PredictorMetadata` entries."""
    return dict(_METADATA_BY_NAME)


def predictor_metadata(predictor_or_name: Any) -> PredictorMetadata:
    """Resolve declarative :class:`PredictorMetadata` for a CLI name, class, or instance.

    For live predictor instances, runtime configuration (such as
    ``DeepTAP(precursor_overhangs=..., max_peptide_length=...)``,
    ``DeepMHCIIpro(use_context=False)``, ``Pepsickle(model_type="in-vitro-2")``,
    or ``MHCflurry(use_flanks=False)``) refines the static class defaults.

    Parameters
    ----------
    predictor_or_name : str, type, callable, or predictor instance
        CLI predictor name (e.g. ``"hlapollo"``, ``"pepsickle"``), class
        (e.g. ``BigMHC_EL``), factory (e.g. ``NetMHCpan``), or live instance.

    Returns
    -------
    PredictorMetadata
    """
    if isinstance(predictor_or_name, PredictorMetadata):
        return predictor_or_name

    if isinstance(predictor_or_name, str):
        name = predictor_or_name.strip()
        key, launcher, use_flanks = pan_spec(name)
        canonical = _METADATA_ALIASES.get(key) or _METADATA_ALIASES.get(key.lower())
        if canonical is None:
            raise KeyError(
                f"Unknown predictor {predictor_or_name!r}; available: "
                f"{', '.join(sorted(_METADATA_BY_NAME))}"
            )
        meta = _METADATA_BY_NAME[canonical]
        if not use_flanks or (launcher and launcher.split("-")[1] in NETMHCPAN42_PEPTIDE_ONLY):
            return replace(meta, name=name.lower(), flank_radius_n=0, flank_radius_c=0,
                           alanine_pad_flanks=False)
        return replace(meta, name=name.lower()) if launcher else meta

    is_instance = not isinstance(predictor_or_name, type) and not callable(predictor_or_name)
    cls_or_fn = type(predictor_or_name) if is_instance else predictor_or_name
    type_name = getattr(cls_or_fn, "__name__", "")
    canonical = _METADATA_ALIASES.get(type_name) or _METADATA_ALIASES.get(type_name.lower())
    if canonical is None and isinstance(cls_or_fn, type):
        for base in cls_or_fn.__mro__[1:]:
            canonical = _METADATA_ALIASES.get(base.__name__)
            if canonical is not None:
                break
    if canonical is None:
        raise KeyError(
            f"No predictor metadata registered for {predictor_or_name!r}"
        )
    meta = _METADATA_BY_NAME[canonical]
    if not is_instance:
        return meta

    # Refine static defaults with live instance settings where applicable.
    updates: dict[str, Any] = {}
    if (getattr(predictor_or_name, "use_context", None) is False
            or getattr(predictor_or_name, "use_flanks", None) is False):
        updates["flank_radius_n"] = 0
        updates["flank_radius_c"] = 0
        updates["alanine_pad_flanks"] = False
    elif canonical.partition("-")[0] in ("netmhcpan42", "netmhciipan43"):
        updates["flank_radius_n"], updates["flank_radius_c"] = predictor_or_name.protein_flank_lengths()
        updates["alanine_pad_flanks"] = predictor_or_name.alanine_pad_flanks

    overhangs = getattr(predictor_or_name, "precursor_overhangs", None)
    if overhangs:
        updates["flank_radius_n"] = max(int(k) for k in overhangs)

    if type_name in ("Pepsickle", "PepsickleCleavage"):
        inner = getattr(predictor_or_name, "predictor", predictor_or_name)
        model_type = getattr(inner, "model_type", "epitope")
        if model_type in ("in-vitro", "in-vitro-2"):
            updates["flank_radius_n"] = 3
            updates["flank_radius_c"] = 3

    inst_max_len = getattr(predictor_or_name, "max_peptide_length", None)
    if isinstance(inst_max_len, int) and not isinstance(inst_max_len, bool):
        updates["max_peptide_length"] = inst_max_len
        if meta.max_precursor_length is not None:
            updates["max_precursor_length"] = min(meta.max_precursor_length, inst_max_len)

    inst_min_len = getattr(predictor_or_name, "min_peptide_length", None)
    if isinstance(inst_min_len, int) and not isinstance(inst_min_len, bool):
        updates["min_peptide_length"] = inst_min_len

    inst_mhc_class = getattr(predictor_or_name, "mhc_class", None)
    if isinstance(inst_mhc_class, str) and inst_mhc_class in VALID_MHC_CLASSES:
        updates["mhc_class"] = inst_mhc_class

    return replace(meta, **updates) if updates else meta


def runtime_requirements(predictor_name: str) -> RuntimeRequirements:
    """Describe the default Linux runtime without probing the installation.

    Parameters
    ----------
    predictor_name : str
        Registered predictor name, including a versioned NetMHC spec.

    Returns
    -------
    RuntimeRequirements
        Host and isolated worker packages, compatibility group and asset setup.
    """
    key, launcher, _ = pan_spec(predictor_name.strip())
    runtime = RUNTIMES[predictor_metadata(key).name]
    if launcher:
        return replace(runtime, manual_assets=(launcher,))
    return runtime


def filter_supported_alleles(
        predictor_name: str, alleles: Iterable[str]) -> tuple[list[str], list[tuple[str, str]]]:
    """Partition requests using the adapter's offline allele rules and local catalogs.

    Parameters
    ----------
    predictor_name : str
        Registered predictor name or versioned NetMHC spec.
    alleles : iterable of str
        Requested identities. A single string is one request.

    Returns
    -------
    supported, rejected : tuple
        Accepted spellings and (original spelling, reason) pairs, preserving
        order and duplicates within each list. An unavailable required catalog
        gives an "unverified" reason. This checks allele eligibility only,
        without running a model or verifying installation readiness.
    """
    from .allele_support import check_alleles

    key, launcher, _ = pan_spec(predictor_name.strip())
    meta = predictor_metadata(key)
    return check_alleles(meta, launcher, [alleles] if isinstance(alleles, str) else alleles)


def is_allele_supported(predictor_name: str, allele: str) -> bool:
    """Check one allele using the same offline rules as filter_supported_alleles.

    Parameters
    ----------
    predictor_name : str
        Predictor name or release spec.
    allele : str
        One allele or class II pair.

    Returns
    -------
    bool
        False for rejected or unverified inputs. Use filter_supported_alleles
        for the reason, particularly on a host without local catalogs.
    """
    supported, _ = filter_supported_alleles(predictor_name, [allele])
    return bool(supported)
