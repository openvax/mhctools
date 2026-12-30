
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

"""
Commandline options for MHC Binding Prediction
"""

from argparse import Action, ArgumentError, BooleanOptionalAction
from functools import partial
import inspect
import logging
import re


from ..metadata import pan_spec
from .help import HelpArgumentParser as ArgumentParser
from .parsing_helpers import parse_int_list


class _LazyPredictor:
    """Lazy-import factory for CLI predictors.

    NOTE: this is an instance, not a class. `isinstance(x, _LazyPredictor(...))`
    and `issubclass(cls, _LazyPredictor(...))` will NOT work against these
    factories. For type checks use `from mhctools import BigMHC` (or
    `from mhctools.bigmhc import BigMHC` / `_resolve()`). Any of those
    paths will eagerly load the underlying heavy dependency (torch/TF),
    which is unavoidable when you need the real class object — the whole
    point of `_LazyPredictor` is to avoid that load until it's needed.
    """
    def __init__(self, module_name, class_name):
        self._module_name = module_name
        self._class_name = class_name
        self._cls = None
        self.__name__ = class_name

    def _resolve(self):
        if self._cls is None:
            from importlib import import_module
            module = import_module(self._module_name, package="mhctools")
            self._cls = getattr(module, self._class_name)
        return self._cls

    def __call__(self, *args, **kwargs):
        return self._resolve()(*args, **kwargs)

    def __getattr__(self, item):
        return getattr(self._resolve(), item)

    def __eq__(self, other):
        if other is self:
            return True
        if isinstance(other, _LazyPredictor):
            return (self._module_name, self._class_name) == (
                other._module_name, other._class_name)
        # Only classes can meaningfully equal a lazy-loaded class reference.
        # Bail out without triggering the import for anything else.
        if not isinstance(other, type):
            return NotImplemented
        return self._resolve() is other

    def __hash__(self):
        return hash((self._module_name, self._class_name))


logger = logging.getLogger(__name__)

_PREDICTORS = {
    "netmhc": _LazyPredictor(".netmhc", "NetMHC"),
    "netmhc3": _LazyPredictor(".netmhc3", "NetMHC3"),
    "netmhc4": _LazyPredictor(".netmhc4", "NetMHC4"),
    "netmhcpan": _LazyPredictor(".netmhc_pan", "NetMHCpan"),
    "netmhcpan4": _LazyPredictor(".netmhc_pan4", "NetMHCpan4"),
    "netmhcpan4-ba": _LazyPredictor(".netmhc_pan4", "NetMHCpan4_BA"),
    "netmhcpan4-el": _LazyPredictor(".netmhc_pan4", "NetMHCpan4_EL"),
    "netmhcpan41": _LazyPredictor(".netmhc_pan41", "NetMHCpan41"),
    "netmhcpan41-ba": _LazyPredictor(".netmhc_pan41", "NetMHCpan41_BA"),
    "netmhcpan41-el": _LazyPredictor(".netmhc_pan41", "NetMHCpan41_EL"),
    "netmhcpan42": _LazyPredictor(".netmhc_pan42", "NetMHCpan42"),
    "netmhcpan42-ba": _LazyPredictor(".netmhc_pan42", "NetMHCpan42_BA"),
    "netmhcpan42-el": _LazyPredictor(".netmhc_pan42", "NetMHCpan42_EL"),
    "netmhcpan28": _LazyPredictor(".netmhc_pan28", "NetMHCpan28"),
    "netmhcpan3": _LazyPredictor(".netmhc_pan3", "NetMHCpan3"),
    "netmhciipan": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan"),
    "netmhciipan3": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan3"),
    "netmhciipan4": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan4"),
    "netmhciipan4-ba": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan4_BA"),
    "netmhciipan4-el": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan4_EL"),
    "netmhciipan43": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan43"),
    "netmhciipan43-ba": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan43_BA"),
    "netmhciipan43-el": _LazyPredictor(".netmhcii_pan", "NetMHCIIpan43_EL"),
    "netmhccons": _LazyPredictor(".netmhc_cons", "NetMHCcons"),
    "netmhcstabpan": _LazyPredictor(".netmhcstabpan", "NetMHCstabpan"),
    "spearmint": _LazyPredictor(".spearmint", "SPEARMINT"),
    "spearmint-stage2": _LazyPredictor(".spearmint", "SPEARMINT_Stage2"),
    "tlstab": _LazyPredictor(".tlstab", "TLStab"),
    "bigmhc": _LazyPredictor(".bigmhc", "BigMHC"),
    "bigmhc-el": _LazyPredictor(".bigmhc", "BigMHC_EL"),
    "bigmhc-im": _LazyPredictor(".bigmhc", "BigMHC_IM"),
    "hlapollo": _LazyPredictor(".hlapollo", "HLApollo"),
    "mhcprime": _LazyPredictor(".checkpoint_models", "MHCPrime"),
    "hlaiipred": _LazyPredictor(".checkpoint_models", "HLAIIPred"),
    "prepibind": _LazyPredictor(".checkpoint_models", "PREpiBind"),
    "prepibind-ms": _LazyPredictor(".checkpoint_models", "prepibind_ms"),
    "prepibind-ic50-500": _LazyPredictor(".checkpoint_models", "prepibind_ic50_500"),
    "prepibind-ic50-1000": _LazyPredictor(".checkpoint_models", "prepibind_ic50_1000"),
    "caphla": _LazyPredictor(".caphla", "CapHLA"),
    "caphla-ba": _LazyPredictor(".caphla", "CapHLA_BA"),
    "caphla-el": _LazyPredictor(".caphla", "CapHLA_EL"),
    "deepmhciipro": _LazyPredictor(".deepmhciipro", "DeepMHCIIpro"),
    "deepmhciipro-el": _LazyPredictor(".deepmhciipro", "DeepMHCIIpro_EL"),
    "deepmhciipro-ba": _LazyPredictor(".deepmhciipro", "DeepMHCIIpro_BA"),
    "deepmhciipro-epi": _LazyPredictor(".deepmhciipro", "DeepMHCIIpro_Epi"),
    "graph-pmhc": _LazyPredictor(".graph_pmhc", "GraphPMHC"),
    "aegis": _LazyPredictor(".aegis", "AEGIS"),
    "netchop": _LazyPredictor(".netchop", "NetChop"),
    "netcleave": _LazyPredictor(".netcleave", "NetCleave"),
    "netcleave-i": _LazyPredictor(".netcleave", "NetCleave_I"),
    "netcleave-ii": _LazyPredictor(".netcleave", "NetCleave_II"),
    "pepsickle": _LazyPredictor(".pepsickle", "Pepsickle"),
    "random": _LazyPredictor(".random_predictor", "RandomBindingPredictor"),
    "smm": _LazyPredictor(".smm", "SMM"),
    "smm-pmbec": _LazyPredictor(".smm", "SMMPMBEC"),
    "netmhcpan-iedb": _LazyPredictor(".iedb", "IedbNetMHCpan"),
    "netmhccons-iedb": _LazyPredictor(".iedb", "IedbNetMHCcons"),
    "smm-iedb": _LazyPredictor(".iedb", "IedbSMM"),
    "smm-pmbec-iedb": _LazyPredictor(".iedb", "IedbSMM_PMBEC"),
    "netmhciipan-iedb": _LazyPredictor(".iedb", "IedbNetMHCIIpan"),
    "mhcflurry": _LazyPredictor(".mhcflurry", "MHCflurry"),
    "mhcflurry-affinity": _LazyPredictor(".mhcflurry", "MHCflurry_Affinity"),
    "mhcflurry-processing": _LazyPredictor(".mhcflurry", "MHCflurry_Processing"),
    "class1-presentation": _LazyPredictor(".class1_presentation", "Class1Presentation"),
    "class1-processing": _LazyPredictor(".class1_processing", "Class1ProcessingPredictor"),
    "mixmhcpred": _LazyPredictor(".mixmhcpred", "MixMHCpred"),
    "mixmhc2pred": _LazyPredictor(".mixmhc2pred", "MixMHC2pred"),
    "prime": _LazyPredictor(".prime", "PRIME"),
    "deeptap": _LazyPredictor(".deeptap", "DeepTAP"),
    "tap-smm": _LazyPredictor(".tap_smm", "TAPSMM"),
    "tap-smm-human": _LazyPredictor(".tap_smm", "HumanTAPSMM"),
    "tap-smm-mouse": _LazyPredictor(".tap_smm", "MouseTAPSMM"),
    "calis": _LazyPredictor(".calis", "Calis"),
    "weirdo": _LazyPredictor(".weirdo", "WEIRDO"),
    "eramer": _LazyPredictor(".eramer", "ERAMER"),
    "deepimmuno": _LazyPredictor(".deepimmuno", "DeepImmuno"),
    "tlimmuno2": _LazyPredictor(".tlimmuno2", "TLimmuno2"),
    "peptiverse": _LazyPredictor(".peptiverse", "PeptiVerse"),
    "peptiverse-cpp": _LazyPredictor(".peptiverse_cpp", "PeptiVerseCPP"),
    "plifepred2": _LazyPredictor(".plifepred2", "PlifePred2"),
    "cavaco": _LazyPredictor(".cavaco", "CavacoHalfLife"),
}


# Keep the original public dict contract: ordinary entries are actual classes
# or factories, while the existing heavyweight backends remain lazy proxies.
# Parser construction needs only names and must not initialize that registry.
_HEAVY_PREDICTORS = frozenset((
    "bigmhc", "bigmhc-el", "bigmhc-im", "caphla", "caphla-ba", "caphla-el",
    "deepmhciipro", "deepmhciipro-el", "deepmhciipro-ba", "deepmhciipro-epi",
    "graph-pmhc", "aegis", "spearmint", "spearmint-stage2", "tlstab",
    "mhcflurry", "mhcflurry-affinity", "mhcflurry-processing",
    "class1-processing", "class1-presentation",
))


def _predictor_registry():
    if "mhc_predictors" not in globals():
        globals()["mhc_predictors"] = {
            name: factory if name in _HEAVY_PREDICTORS else factory._resolve()
            for name, factory in _PREDICTORS.items()
        }
    return globals()["mhc_predictors"]


def __getattr__(name):
    if name == "mhc_predictors":
        return _predictor_registry()
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def __dir__():
    return sorted(set(globals()) | {"mhc_predictors"})


def _predictor_names():
    # Honor caller changes to the public registry after it has been requested.
    return globals().get("mhc_predictors", _PREDICTORS).keys()


def resolve_predictor(name):
    """Resolve one CLI predictor by name without eagerly importing all predictors.

    Honors overrides in ``mhc_predictors`` when the full public registry has
    already been materialized (for example via tests or downstream plugins).
    """
    name, launcher, use_flanks = pan_spec(name)
    registry = globals().get("mhc_predictors")
    if registry is not None:
        factory = registry[name]
    else:
        factory = _PREDICTORS[name]
        if name not in _HEAVY_PREDICTORS:
            factory = factory._resolve()
    options: dict = {"program_name": launcher} if launcher else {}
    if not use_flanks:
        options["use_flanks"] = False
    return partial(factory, **options) if options else factory


def supports_alanine_padding(factory):
    """Only forward the option to predictors declaring it, even in a mixed panel."""
    return "alanine_pad_flanks" in inspect.signature(factory).parameters


def add_flank_padding_arg(parser):
    """Register the same terminal padding choice for protein and table scoring."""
    parser.add_argument(
        "--alanine-pad-flanks", action=BooleanOptionalAction, default=None,
        help="Fill missing positions in short NetMHCpan 4.2 and NetMHCIIpan 4.3 "
             "flanks with A (default). Use --no-alanine-pad-flanks for X padding. "
             "Peptide-only scoring is unchanged.")


def _cls_accepts(cls, param_name):
    """Check whether a predictor class/factory accepts a given __init__ parameter."""
    # Unwrap lazy predictors so inspect sees the real class.
    if isinstance(cls, _LazyPredictor):
        cls = cls._resolve()
    sig = inspect.signature(cls)
    if any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig.parameters.values()):
        return True
    return param_name in sig.parameters


def _parse_predictor_names(value):
    """Normalize a single CLI token: lowercase, split on commas, validate."""
    from .._validation import unknown_choice_message

    names = [s.strip().lower() for s in value.split(",") if s.strip()]
    for name in names:
        if pan_spec(name)[0] not in _predictor_names():
            from argparse import ArgumentTypeError
            raise ArgumentTypeError(
                unknown_choice_message("predictor", name, _predictor_names())
            )
    return names


def _parse_num_workers(value):
    """Parse ``--mhc-num-workers`` / ``--num-workers`` as ``'auto'`` or a positive integer."""
    from argparse import ArgumentTypeError

    text = str(value).strip().lower()
    if text == "auto":
        return "auto"
    try:
        parsed = int(text)
    except ValueError:
        raise ArgumentTypeError(
            f"Worker count must be 'auto' or a positive integer, got {value!r}"
        ) from None
    if parsed < 1:
        raise ArgumentTypeError(
            f"Worker count must be >= 1, got {parsed!r}"
        )
    return parsed


def _complete_predictor_names(prefix, **kwargs):
    head, separator, tail = prefix.rpartition(",")
    return [head + separator + name for name in sorted(_predictor_names())
            if name.startswith(tail.lower())]


class ExtendPeptideLengths(Action):
    """Collect distinct lengths in command-line order across repeated options."""

    def __call__(self, parser, namespace, values, option_string=None):
        previous = getattr(namespace, self.dest, None)
        if previous is None or previous is self.default:
            setattr(namespace, self.dest, values)
            return
        overlap = sorted(set(previous).intersection(values))
        if overlap:
            raise ArgumentError(self, f"Repeated peptide lengths: {overlap}")
        setattr(namespace, self.dest, [*previous, *values])


class _StoreAlleleArguments(Action):
    """Accept multiple arguments while retaining the embedded CLI's string API."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, ""):
            logger.warning(
                "Repeated --mhc-alleles replaces earlier values. "
                "Supply all alleles after one --mhc-alleles option.")
        setattr(namespace, self.dest, " ".join(values))


def add_mhc_args(arg_parser, *, predictor_required=True, standalone=False):
    """Add the shared predictor options to an application's parser.

    Parameters
    ----------
    arg_parser : argparse.ArgumentParser
        Parser to extend.
    predictor_required : bool, optional
        Require ``--predictor`` / ``--mhc-predictor`` during parsing (default
        True). Set False for applications that can replay saved predictions.
        Calling ``predictors_from_args`` still requires an explicit predictor
        selection.
    standalone : bool, optional
        When True (used by :func:`make_mhc_arg_parser` for the standalone
        ``mhctools`` CLI), also register unprefixed ``--device`` and
        ``--num-workers`` aliases alongside ``--mhc-device`` and
        ``--mhc-num-workers``. Embedded host parsers (such as ``isovar``,
        ``topiary``, or ``vaxrank``) default to False so host-owned flags
        like ``--num-workers`` never collide.
    """
    mhc_options_arg_group = arg_parser.add_argument_group(
        title="Prediction Options",
        description="Model selection and prediction options")
    add_flank_padding_arg(mhc_options_arg_group)

    mhc_options_arg_group.add_argument(
        "--predictor",
        "--mhc-predictor",
        dest="mhc_predictor",
        action="extend",
        nargs="+",
        type=_parse_predictor_names,
        required=predictor_required,
        help=(
            "One or more predictor names; repeatable, space- or comma-separated "
            "('--mhc-predictor' is an alias). "
            "Compare installed builds with '--predictor netmhcpan42c netmhcpan42f' "
            "(also accepts launcher names like netMHCpan-4.2c). Append -no-flank "
            "to a 4.2 class I or 4.3 class II spec for peptide-only scoring. Other examples include "
            "'--predictor mhcflurry calis weirdo', "
            "'--predictor mhcflurry,calis,weirdo', or "
            "'--predictor mhcflurry --predictor calis'. "
            "Available: %s" % ", ".join(sorted(_predictor_names()))
        )).completer = _complete_predictor_names

    mhc_options_arg_group.add_argument(
        "--predictor-path",
        "--mhc-predictor-path",
        dest="mhc_predictor_path",
        help="Executable or BigMHC, CapHLA or NetCleave installation path "
             "('--mhc-predictor-path' is an alias)",
        default=None,
        required=False)

    mhc_options_arg_group.add_argument(
        "--predictor-models-path",
        "--mhc-predictor-models-path",
        dest="mhc_predictor_models_path",
        help="Model path for MHCflurry, WEIRDO or NetCleave "
             "('--mhc-predictor-models-path' is an alias).")

    mhc_options_arg_group.add_argument(
        "--mixmhcpred-python",
        help="Isolated pandas<3 Python executable for MixMHCpred or PRIME; "
             "overrides MIXMHCPRED_PYTHON without changing host dependencies.")

    device_flags = ("--mhc-device", "--device") if standalone else ("--mhc-device",)
    device_alias_note = " ('--device' is an alias)" if standalone else ""
    mhc_options_arg_group.add_argument(
        *device_flags,
        dest="mhc_device",
        default=None,
        help="Execution device override ('auto', 'cuda', 'cuda:<idx>', 'mps', "
             "'cpu', or 'cpu:<workers>'). Defaults to 'auto' (or $MHCTOOLS_DEVICE)"
             + device_alias_note + ".")

    workers_flags = (
        ("--mhc-num-workers", "--num-workers")
        if standalone
        else ("--mhc-num-workers",)
    )
    workers_alias_note = " ('--num-workers' is an alias)" if standalone else ""
    mhc_options_arg_group.add_argument(
        *workers_flags,
        dest="mhc_num_workers",
        type=_parse_num_workers,
        default=None,
        help="Worker count override ('auto' or positive integer) for "
             "multi-process CPU or multi-GPU predictors. Defaults to 'auto' "
             "(or $MHCTOOLS_NUM_WORKERS)" + workers_alias_note + ".")

    lengths = mhc_options_arg_group.add_mutually_exclusive_group()
    lengths.add_argument(
        "--mhc-peptide-lengths",
        type=parse_int_list,
        action=ExtendPeptideLengths,
        help="Distinct positive lengths or ascending ranges, e.g. '9' or '8-12' or '8,9,10'. "
             "Repeat to add more lengths without overlap. "
             "Defaults to each predictor's own default lengths (8-12 for "
             "class I predictors supporting 8-12mers such as MHCflurry, "
             "NetMHCpan, MixMHCpred, PRIME, and Pepsickle; 9 for legacy "
             "allele-specific NetMHC/SMM; 15-20 for NetMHCIIpan).")

    lengths.add_argument(
        "--mhc-epitope-lengths",
        type=parse_int_list,
        action=ExtendPeptideLengths,
        help="Deprecated name for --mhc-peptide-lengths")

    mhc_options_arg_group.add_argument(
        "--mhc-alleles-file",
        help="File with one HLA allele per line")

    mhc_options_arg_group.add_argument(
        "--mhc-alleles",
        nargs="+",
        action=_StoreAlleleArguments,
        metavar="ALLELE",
        default="",
        help="One or more alleles, as separate quoted values or a quoted "
             "comma/space-separated list. Quote '*' to prevent shell expansion. "
             "E.g. --mhc-alleles 'HLA-A*02:01' 'HLA-B*07:02'. Required (here or via "
             "--mhc-alleles-file) for every allele-specific predictor; "
             "there is no default allele. Repeating --mhc-alleles replaces earlier values.")

    return mhc_options_arg_group


def make_mhc_arg_parser(**kwargs):
    parser = ArgumentParser(**kwargs)
    add_mhc_args(parser, standalone=True)
    return parser

def mhc_alleles_from_args(args):
    from ..allele_normalization import normalize_allele_name_or_raw

    # normalize_allele_name_or_raw keeps exotic / non-human alleles that
    # mhcgnomes can't parse (e.g. BoLA-amani.1, H-2-Qa1) instead of raising,
    # matching the commandline predictors' keep-unparseable behavior (#220).
    alleles = [
        normalize_allele_name_or_raw(allele)
        for allele in re.split(r"[\s,]+", args.mhc_alleles.strip())
        if allele
    ]
    if args.mhc_alleles_file:
        with open(args.mhc_alleles_file) as f:
            for line in f:
                line = line.strip()
                if line:
                    alleles.append(normalize_allele_name_or_raw(line))
    if len(alleles) == 0:
        raise ValueError(
            "MHC alleles required (use --mhc-alleles or --mhc-alleles-file)")
    return alleles

def _flatten_predictor_names(args):
    """Flatten the nested list from nargs="+" + comma-splitting type function."""
    raw = args.mhc_predictor or []  # list of lists, or None when optional
    names = [name for group in raw for name in group]
    if not names:
        raise ValueError("MHC predictor required (use --predictor or --mhc-predictor)")
    return names

PATH_PARAMETERS = {
    "mhc_predictor_path": ("bigmhc_path", "caphla_path", "netcleave_path", "program_name"),
    "mhc_predictor_models_path": ("models_path", "model_path"),
}


def _build_predictor(cls, name, alleles, peptide_lengths, args):
    """Build a single predictor instance, passing only kwargs it accepts."""
    kwargs = {}
    if getattr(args, "alanine_pad_flanks", None) is not None and supports_alanine_padding(cls):
        kwargs["alanine_pad_flanks"] = args.alanine_pad_flanks
    if alleles is not None and _cls_accepts(cls, "alleles"):
        kwargs["alleles"] = alleles
    if peptide_lengths is not None and _cls_accepts(cls, "default_peptide_lengths"):
        kwargs["default_peptide_lengths"] = peptide_lengths
    for attr, parameters in PATH_PARAMETERS.items():
        path = getattr(args, attr, None)
        if path:
            for parameter in parameters:
                if _cls_accepts(cls, parameter):
                    kwargs[parameter] = path
                    break
    if getattr(args, "mixmhcpred_python", None):
        if name == "mixmhcpred":
            kwargs["python_executable"] = args.mixmhcpred_python
        elif name == "prime":
            kwargs["mixmhcpred_python"] = args.mixmhcpred_python
    device = getattr(args, "mhc_device", None)
    if device is not None and _cls_accepts(cls, "device"):
        kwargs["device"] = device
    num_workers = getattr(args, "mhc_num_workers", None)
    if num_workers is not None:
        if _cls_accepts(cls, "num_workers"):
            kwargs["num_workers"] = num_workers
        elif _cls_accepts(cls, "process_limit"):
            kwargs["process_limit"] = -1 if num_workers == "auto" else num_workers
    logger.info("Building predictor %s(%s)",
                getattr(cls, "__name__", name), kwargs)
    return cls(**kwargs)


def predictors_from_args(args):
    """Build predictor instances from --mhc-predictor.

    Returns a list of instantiated predictor objects.
    """
    names = _flatten_predictor_names(args)
    if getattr(args, "mhc_predictor_path", None) and any(pan_spec(n)[1] for n in names):
        raise ValueError("--predictor-path cannot override a versioned NetMHC launcher")
    if getattr(args, "mixmhcpred_python", None) and not set(names) & {"mixmhcpred", "prime"}:
        raise ValueError("--mixmhcpred-python requires MixMHCpred or PRIME selection")

    resolved = {name: resolve_predictor(name) for name in dict.fromkeys(names)}
    if (getattr(args, "alanine_pad_flanks", None) is not None
            and not any(map(supports_alanine_padding, resolved.values()))):
        raise ValueError("Flank padding requires NetMHCpan 4.2 or NetMHCIIpan 4.3")

    device = getattr(args, "mhc_device", None)
    if device is not None:
        if not str(device).strip():
            raise ValueError("--mhc-device / --device must be a non-empty string")
        if not any(_cls_accepts(resolved[n], "device") for n in names):
            raise ValueError(
                f"--mhc-device / --device is not supported by selected predictor(s): {', '.join(names)}"
            )
    num_workers = getattr(args, "mhc_num_workers", None)
    if num_workers is not None and not any(
        _cls_accepts(resolved[n], "num_workers")
        or _cls_accepts(resolved[n], "process_limit")
        for n in names
    ):
        raise ValueError(
            f"--mhc-num-workers / --num-workers is not supported by selected predictor(s): {', '.join(names)}"
        )

    for attr, parameters in PATH_PARAMETERS.items():
        path = getattr(args, attr, None)
        if path is None:
            continue
        option = "--" + attr.removeprefix("mhc_").replace("_", "-")
        if not path or not any(_cls_accepts(resolved[n], param)
                               for n in names for param in parameters):
            hint = ""
            if attr == "mhc_predictor_path" and {"mhcflurry", "mhcflurry-affinity"}.intersection(names):
                hint = " Use --predictor-models-path for MHCflurry weights."
            raise ValueError(
                f"{option} requires a nonempty path and a compatible predictor "
                f"(selected {', '.join(names)}).{hint}")

    # Fetch alleles only if at least one predictor needs them
    needs_alleles = any(_cls_accepts(resolved[n], "alleles") for n in names)
    alleles = None
    if needs_alleles:
        alleles = mhc_alleles_from_args(args)

    peptide_lengths = getattr(args, "mhc_peptide_lengths", None)
    if not peptide_lengths:
        peptide_lengths = getattr(args, "mhc_epitope_lengths", None)

    return [
        _build_predictor(resolved[name], name, alleles, peptide_lengths, args)
        for name in names
    ]


def mhc_binding_predictor_from_args(args):
    """Build a single predictor from --mhc-predictor (legacy entry point)."""
    names = _flatten_predictor_names(args)
    if len(names) != 1:
        raise ValueError(
            "mhc_binding_predictor_from_args expects exactly one predictor, "
            "got %d. Use predictors_from_args for multiple." % len(names))
    return predictors_from_args(args)[0]
