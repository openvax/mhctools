# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Wrapper for the NetMHCstabpan peptide-MHC stability predictor.

On modern Linux distributions with glibc 2.41+ (e.g. Debian Trixie), the
compiled ``netMHCstabpan`` 1.0b driver binary hits undefined behavior when
assembling its temporary ``0.dat`` input file, dropping the peptide so that
9-mers fail outright and 8/10/11/12-mers silently score the bare MHC
pseudosequence (#998). DTU's neural-network scoring binary ``nnlinplayer``
itself is unaffected.

When a local NetMHCstabpan installation layout (``nnlinplayer``,
``data/syn/synaps``, ``data/MHC_pseudo.dat``, and ``data/threshold``) is
resolved and no custom CLI ``extra_flags`` require the outer ``netMHCstabpan``
driver (such as ``-ia`` affinity combination or ``-hlaseq``), this wrapper
reproduces DTU's exact 9-mer core expansion (``pep28mer`` / ``pep2lmer``),
invokes ``nnlinplayer`` directly on properly formatted ``<core><pseudo>``
files, averages core scores, computes ``Thalf(h) = -1 / log2(pred)``, and
looks up ``%Rank_Stab`` from ``data/threshold/<pseudo>.thr``.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from dataclasses import dataclass
import logging
import math
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import tempfile
import threading

from .base_commandline_predictor import (
    BaseCommandlinePredictor,
    _supported_alleles_cache,
    _unique_in_order,
)
from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection
from .dtu import host_platform, predictor_command
from .parsing import parse_netmhcstabpan
from .pred import Kind, PeptideResult

logger = logging.getLogger(__name__)

_BASE_DETERMINE_SUPPORTED_ALLELES = (
    BaseCommandlinePredictor._determine_supported_alleles
)

_SETENV_NMHOME_RE = re.compile(
    r"(?m)^[ \t]*setenv[ \t]+NMHOME[ \t]+([^\r\n#]+)"
)
_EXEC_LINE_RE = re.compile(r"(?m)^[ \t]*exec[ \t]+([^\r\n#]+)")
_ENV_VAR_RE = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}|\$([A-Za-z_][A-Za-z0-9_]*)")
_NNLINPLAYER_CHUNK_LINES = 4096
_NNLINPLAYER_MIN_PARALLEL_LINES = 512
_STABPAN_MAX_PRED = 1.0 - 1e-12
_STABPAN_RANK_FALLBACK = 50.0
_CORRUPTION_MIN_DISTINCT_PEPTIDES = 5

_CACHE_LOCK = threading.Lock()
_PSEUDO_CACHE: dict[tuple[str, int, int], dict[str, str]] = {}
_THRESHOLD_CACHE: dict[tuple[str, str], tuple[tuple[float, float], ...] | None] = {}


@dataclass(frozen=True)
class NetMHCstabpanLayout:
    """Resolved file layout of a local NetMHCstabpan 1.0 installation."""

    root: Path
    rdir: Path
    px_dir: Path
    nnlinplayer: Path
    synaps: Path
    mhc_pseudo: Path
    threshold_dir: Path


def _expand_script_path_expr(expr: str, script_dir: Path) -> Path | None:
    """Expand ``$0:h`` and environment variables in a launcher path expression."""
    raw = expr.strip()
    if len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in ("'", '"'):
        raw = raw[1:-1]
    raw = raw.replace("$0:h", str(script_dir))

    missing_var = False

    def _replace(match: re.Match[str]) -> str:
        nonlocal missing_var
        name = match.group(1) or match.group(2)
        val = os.environ.get(name)
        if val is None:
            missing_var = True
            return match.group(0)
        return val

    expanded = _ENV_VAR_RE.sub(_replace, raw)
    if missing_var or not expanded:
        return None
    return Path(expanded).expanduser()


def _extract_script_candidates(
        script_path: Path,
        *,
        depth: int = 0) -> list[Path]:
    """Inspect a tcsh/sh launcher script for ``setenv NMHOME`` or ``exec`` targets."""
    if depth > 2:
        return []
    try:
        st = script_path.stat()
    except OSError:
        return []
    if st.st_size > 1024 * 1024:
        return []
    try:
        with script_path.open("rb") as handle:
            prefix = handle.read(2)
            if prefix != b"#!":
                return []
            text = (prefix + handle.read()).decode("latin-1", errors="ignore")
    except OSError:
        return []

    candidates: list[Path] = []
    script_dir = script_path.parent
    for match in _SETENV_NMHOME_RE.finditer(text):
        path = _expand_script_path_expr(match.group(1), script_dir)
        if path is not None:
            candidates.append(path)

    for match in _EXEC_LINE_RE.finditer(text):
        try:
            tokens = shlex.split(match.group(1))
        except ValueError:
            continue
        if not tokens:
            continue
        target = _expand_script_path_expr(tokens[0], script_dir)
        if target is None:
            continue
        candidates.append(target.parent)
        if target.is_file() and target != script_path:
            candidates.extend(_extract_script_candidates(target, depth=depth + 1))
    return candidates


def _platform_dir_matches_host(plat_name: str) -> bool:
    """Return False when a directory name clearly belongs to a different OS."""
    system = platform.system()
    if plat_name.startswith(("Linux_", "Darwin_", "Windows_")):
        return plat_name.startswith(system + "_")
    return True


def _candidate_rdirs(candidate: Path, *, _depth: int = 0) -> list[tuple[Path, Path]]:
    """Yield ``(root, rdir)`` pairs under *candidate* in preference order."""
    if not candidate.is_dir():
        return []
    pairs: list[tuple[Path, Path]] = []
    seen: set[Path] = set()

    def _add(root: Path, rdir: Path) -> None:
        if rdir not in seen and rdir.is_dir():
            seen.add(rdir)
            pairs.append((root, rdir))

    # Direct platform rdir (e.g. <root>/Linux_x86_64)
    if (candidate / "bin" / "nnlinplayer").is_file() and _platform_dir_matches_host(
        candidate.name
    ):
        _add(candidate.parent, candidate)

    # Known platform subdirectories under <root>
    system = platform.system()
    machine = platform.machine()
    preferred = [
        host_platform("netmhcstabpan"),
        f"{system}_{machine}",
    ]
    if system == "Linux" and machine in ("aarch64", "arm64"):
        preferred.extend(["Linux_arm64", "Linux_aarch64"])
    elif system == "Darwin" and machine in ("arm64", "aarch64"):
        preferred.extend(["Darwin_arm64", "Darwin_x86_64"])
    for plat in dict.fromkeys(preferred):
        plat_dir = candidate / plat
        if (plat_dir / "bin" / "nnlinplayer").is_file():
            _add(candidate, plat_dir)

    # Fallback: any sibling matching the current OS prefix
    try:
        entries = sorted(candidate.iterdir())
    except OSError:
        entries = []
    for entry in entries:
        if not entry.is_dir():
            continue
        if (
            entry.name.startswith(system + "_")
            and (entry / "bin" / "nnlinplayer").is_file()
        ):
            _add(candidate, entry)
        elif _depth < 1 and entry.name.lower().startswith("netmhcstabpan"):
            for root, rdir in _candidate_rdirs(entry, _depth=_depth + 1):
                _add(root, rdir)
    return pairs


def resolve_netmhcstabpan_layout(program_name: str) -> NetMHCstabpanLayout | None:
    """Resolve a local NetMHCstabpan 1.0 installation for direct ``nnlinplayer`` use.

    Returns ``None`` when *program_name* cannot be located or does not live
    inside a complete DTU NetMHCstabpan 1.0 tree (e.g. a container wrapper or
    mock executable).
    """
    if not program_name:
        return None
    if os.path.sep in program_name or (os.path.altsep and os.path.altsep in program_name):
        exe_path = Path(program_name).expanduser()
    else:
        found = shutil.which(program_name)
        if not found:
            return None
        exe_path = Path(found)
    if not exe_path.is_file():
        return None

    candidate_dirs: list[Path] = []
    seen_dirs: set[Path] = set()

    def _add_dir(path: Path) -> None:
        if path not in seen_dirs:
            seen_dirs.add(path)
            candidate_dirs.append(path)

    script_paths = [exe_path]
    resolved_exe = exe_path.resolve()
    if resolved_exe != exe_path:
        script_paths.append(resolved_exe)

    for sp in script_paths:
        for extracted in _extract_script_candidates(sp):
            _add_dir(extracted)
    for sp in script_paths:
        _add_dir(sp.parent)
        _add_dir(sp.parent.parent)
        _add_dir(sp.parent.parent.parent)

    for cand in candidate_dirs:
        for root, rdir in _candidate_rdirs(cand):
            nnlinplayer = rdir / "bin" / "nnlinplayer"
            if not (nnlinplayer.is_file() and os.access(nnlinplayer, os.X_OK)):
                continue
            if (rdir / "data").is_dir():
                data_dir = rdir / "data"
                px_dir = rdir
            elif (root / "data").is_dir():
                data_dir = root / "data"
                px_dir = root
            else:
                continue
            synaps = data_dir / "syn" / "synaps"
            mhc_pseudo = data_dir / "MHC_pseudo.dat"
            threshold_dir = data_dir / "threshold"
            if synaps.is_file() and mhc_pseudo.is_file() and threshold_dir.is_dir():
                return NetMHCstabpanLayout(
                    root=root,
                    rdir=rdir,
                    px_dir=px_dir,
                    nnlinplayer=nnlinplayer,
                    synaps=synaps,
                    mhc_pseudo=mhc_pseudo,
                    threshold_dir=threshold_dir,
                )
    return None


def load_netmhcstabpan_pseudosequences(path: Path) -> dict[str, str]:
    """Read DTU's ``MHC_pseudo.dat`` into ``{native_allele: 34aa_pseudo}``."""
    resolved = os.path.realpath(path)
    st = os.stat(resolved)
    cache_key = (resolved, st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _PSEUDO_CACHE.get(cache_key)
    if cached is not None:
        return cached

    mapping: dict[str, str] = {}
    with open(resolved, encoding="ascii", errors="ignore") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split()
            if len(parts) >= 2:
                mapping[parts[0]] = parts[1]

    with _CACHE_LOCK:
        return _PSEUDO_CACHE.setdefault(cache_key, mapping)


def load_netmhcstabpan_thresholds(
        threshold_dir: Path,
        pseudosequence: str) -> tuple[tuple[float, float], ...] | None:
    """Load ``(rank, score)`` calibration knots from ``<pseudo>.thr``."""
    cache_key = (os.path.realpath(threshold_dir), pseudosequence)
    with _CACHE_LOCK:
        if cache_key in _THRESHOLD_CACHE:
            return _THRESHOLD_CACHE[cache_key]

    thr_path = threshold_dir / f"{pseudosequence}.thr"
    if not thr_path.is_file():
        with _CACHE_LOCK:
            _THRESHOLD_CACHE[cache_key] = None
        return None

    knots: list[tuple[float, float]] = []
    with thr_path.open(encoding="ascii", errors="ignore") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split()
            if len(parts) >= 3:
                knots.append((float(parts[0]), float(parts[2])))
    result = tuple(knots)
    with _CACHE_LOCK:
        return _THRESHOLD_CACHE.setdefault(cache_key, result)


def expand_netmhcstabpan_cores(peptide: str) -> list[str]:
    """Expand a peptide into DTU NetMHCstabpan 1.0 9-mer binding cores.

    Matches DTU's ``pep28mer`` (5 single-``X`` insertions at positions 3..7 for
    8-mers), identity for 9-mers, and ``pep2lmer`` (6 contiguous deletions
    preserving N-terminal prefix ``[:i]`` and C-terminal suffix ``[L-9+i:]``
    for ``i in 3..8``) for 10+ mers.
    """
    length = len(peptide)
    if length < 8:
        raise ValueError(
            f"NetMHCstabpan requires peptides of length >= 8, got {length} ({peptide!r})"
        )
    if length == 9:
        return [peptide]
    if length == 8:
        return [peptide[:i] + "X" + peptide[i:] for i in range(3, 8)]
    return [peptide[:i] + peptide[length - 9 + i:] for i in range(3, 9)]


def netmhcstabpan_half_life(pred: float) -> float:
    """Convert raw NetMHCstabpan sigmoid score to half-life in hours.

    Uses DTU's exact transform ``Thalf(h) = -1 / log2(pred)`` for
    ``0 < pred < 1``, returning ``0.0`` for ``pred <= 0``.
    """
    if not math.isfinite(pred) or pred <= 0.0:
        return 0.0
    clamped = min(float(pred), _STABPAN_MAX_PRED)
    return -1.0 / math.log2(clamped)


def netmhcstabpan_percentile_rank(
        pred: float,
        thresholds: Sequence[tuple[float, float]] | None) -> float | None:
    """Map raw NetMHCstabpan prediction score to ``%Rank_Stab``.

    Reproduces DTU's exact stepwise threshold lookup: returns the first knot
    rank whose threshold score is strictly less than *pred*, or ``50.0`` when
    *pred* falls below all knots.
    """
    if thresholds is None:
        return None
    for knot_rank, knot_score in thresholds:
        if pred > knot_score:
            return float(knot_rank)
    return _STABPAN_RANK_FALLBACK


def _run_nnlinplayer_chunk(
        layout: NetMHCstabpanLayout,
        dat_lines: Sequence[str],
        env: dict[str, str] | None = None) -> list[float]:
    """Run ``nnlinplayer`` on one chunk of ``<9mer_core><34aa_pseudo>`` lines."""
    fd, dat_path = tempfile.mkstemp(prefix="mhctools_stabpan_", suffix=".dat")
    try:
        with os.fdopen(fd, "w", encoding="ascii") as handle:
            handle.write("\n".join(dat_lines))
            handle.write("\n")
        cmd = [
            str(layout.nnlinplayer),
            "-x",
            "-seqinp",
            "-px",
            str(layout.px_dir),
            str(layout.synaps),
            "-pt",
            "0",
            "-s",
            dat_path,
        ]
        # Note: DTU's nnlinplayer C main() omits `return 0;` and exits with
        # returncode 1 even on complete success; validate via parsed outputs.
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=False,
            env=env,
        )
    finally:
        with suppress(OSError):
            os.remove(dat_path)

    scores: list[float] = []
    for line in proc.stdout.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        try:
            val = float(stripped)
        except ValueError as exc:
            tail = "\n".join(
                (proc.stdout + "\n" + proc.stderr).splitlines()[-12:]
            )
            raise RuntimeError(
                f"NetMHCstabpan nnlinplayer returned unexpected output "
                f"(exit code {proc.returncode}): {stripped!r}\n{tail}"
            ) from exc
        if not math.isfinite(val):
            raise RuntimeError(
                f"NetMHCstabpan nnlinplayer returned non-finite score {val!r}"
            )
        scores.append(val)

    if len(scores) != len(dat_lines):
        tail = "\n".join(
            (proc.stdout + "\n" + proc.stderr).splitlines()[-12:]
        )
        raise RuntimeError(
            f"NetMHCstabpan nnlinplayer returned {len(scores)} score(s) for "
            f"{len(dat_lines)} input core(s) (exit code {proc.returncode}).\n{tail}"
        )
    return scores


def _check_subprocess_glibc_corruption(predictions) -> None:
    """Detect silent glibc 2.41+ ``0.dat`` constant-output corruption (#998).

    On Debian Trixie (glibc 2.41), the compiled ``netMHCstabpan`` binary can
    drop the peptide when constructing ``0.dat`` for 8/10/11/12-mers, scoring
    the bare MHC pseudosequence repeatedly and emitting identical non-zero
    ``(Thalf, %Rank_Stab)`` for every peptide of a given length and allele.
    """
    by_group: dict[tuple[str, int], list[tuple[str, float | None, float | None]]] = (
        defaultdict(list)
    )
    for pred in predictions:
        by_group[(pred.allele, len(pred.peptide))].append(
            (pred.peptide, pred.score, pred.percentile_rank)
        )

    for (allele, length), rows in by_group.items():
        distinct_peps = {pep for pep, _, _ in rows}
        if len(distinct_peps) < _CORRUPTION_MIN_DISTINCT_PEPTIDES:
            continue
        distinct_outputs = {(score, rank) for _, score, rank in rows}
        if len(distinct_outputs) != 1:
            continue
        score, rank = next(iter(distinct_outputs))
        if score is None or score <= 0.0:
            continue
        # Only flag when anchor residues genuinely vary across the batch.
        p2_set = {pep[1] for pep in distinct_peps if len(pep) >= 2}
        pc_set = {pep[-1] for pep in distinct_peps if pep}
        if len(p2_set) < 2 and len(pc_set) < 2:
            continue
        raise RuntimeError(
            f"NetMHCstabpan returned identical stability score ({score}) and "
            f"percentile rank ({rank}) for all {len(distinct_peps)} distinct "
            f"{length}-mer peptides on {allele}. This is a known symptom of "
            f"the NetMHCstabpan 1.0b glibc 2.41+ 0.dat bug (#998) where the "
            f"driver drops peptide sequences and scores the bare MHC "
            f"pseudosequence. Ensure a complete NetMHCstabpan 1.0 directory "
            f"(with bin/nnlinplayer, data/MHC_pseudo.dat, data/syn/synaps, "
            f"and data/threshold/) is available so mhctools can invoke "
            f"nnlinplayer directly."
        )


class NetMHCstabpan(BaseCommandlinePredictor):
    """Wrapper for NetMHCstabpan peptide-MHC complex stability predictions.

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    program_name : str, optional
        NetMHCstabpan executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHCstabpan processes.
    extra_flags : iterable of str, optional
        Additional command-line flags forwarded to NetMHCstabpan.
    flags : iterable of str, optional
        Legacy alias for ``extra_flags``.
    """

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCstabpan",
            process_limit=-1,
            flags=(),
            extra_flags=(),
            num_workers=None):
        """
        Wrapper for NetMHCstabpan.
        """
        combined_flags = list(flags or ()) + list(extra_flags or ())
        resolved_program = predictor_command(program_name)
        layout = resolve_netmhcstabpan_layout(resolved_program)
        self._nnlinplayer_layout = layout

        # When direct nnlinplayer layout is available and tests have not
        # monkeypatched supported-allele probing, seed the catalog directly
        # from data/MHC_pseudo.dat so NetMHCstabpan works even without tcsh
        # or a working outer netMHCstabpan driver (#998).
        if (
            layout is not None
            and not combined_flags
            and BaseCommandlinePredictor._determine_supported_alleles
            is _BASE_DETERMINE_SUPPORTED_ALLELES
        ):
            cache_key = (resolved_program, "-listMHC")
            if cache_key not in _supported_alleles_cache:
                pseudos = load_netmhcstabpan_pseudosequences(layout.mhc_pseudo)
                if pseudos:
                    _supported_alleles_cache[cache_key] = frozenset(pseudos)

        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            parse_output_fn=parse_netmhcstabpan,
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            extra_flags=combined_flags,
            process_limit=process_limit,
            num_workers=num_workers,
            group_peptides_by_length=True)

    def _default_pred_kind(self):
        return Kind.pMHC_stability

    def _can_use_direct_nnlinplayer(self) -> bool:
        layout = getattr(self, "_nnlinplayer_layout", None)
        if layout is None or self.extra_flags:
            return False
        if type(self).run_commands_and_collect_predictions is not _ORIG_STABPAN_COLLECT:
            return False
        if type(self).run_prediction_commands is not BaseCommandlinePredictor.run_prediction_commands:
            return False
        return True

    def run_commands_and_collect_predictions(
            self,
            commands,
            input_filenames,
            temp_dir_list,
            sequence_key_mapping=None):
        collection = super().run_commands_and_collect_predictions(
            commands=commands,
            input_filenames=input_filenames,
            temp_dir_list=temp_dir_list,
            sequence_key_mapping=sequence_key_mapping,
        )
        _check_subprocess_glibc_corruption(collection)
        return collection

    def _score_unique_pairs_nnlinplayer(
            self,
            unique_pairs: Sequence[tuple[str, str]]) -> dict[tuple[str, str], tuple[float, float | None]]:
        """Score unique ``(peptide, pseudosequence)`` pairs via ``nnlinplayer``."""
        layout = self._nnlinplayer_layout
        assert layout is not None
        if not unique_pairs:
            return {}

        dat_lines: list[str] = []
        slices: list[tuple[tuple[str, str], int, int]] = []
        for peptide, pseudo in unique_pairs:
            cores = expand_netmhcstabpan_cores(peptide)
            start = len(dat_lines)
            for core in cores:
                dat_lines.append(core + pseudo)
            slices.append(((peptide, pseudo), start, len(cores)))

        total_lines = len(dat_lines)
        n_chunks_est = max(1, math.ceil(total_lines / _NNLINPLAYER_CHUNK_LINES))
        effective_limit, env_overrides = self._resolve_worker_plan(
            workload_size=max(
                n_chunks_est,
                total_lines // _NNLINPLAYER_MIN_PARALLEL_LINES,
            ),
            log_plan=False,
        )
        child_env = None
        if env_overrides:
            child_env = dict(os.environ)
            child_env.update(env_overrides)

        if effective_limit == 1 or total_lines <= _NNLINPLAYER_MIN_PARALLEL_LINES:
            chunks = [dat_lines]
        else:
            max_workers = effective_limit if effective_limit > 0 else (os.cpu_count() or 1)
            chunk_size = min(
                _NNLINPLAYER_CHUNK_LINES,
                max(_NNLINPLAYER_MIN_PARALLEL_LINES, math.ceil(total_lines / max_workers)),
            )
            chunks = [
                dat_lines[i:i + chunk_size]
                for i in range(0, total_lines, chunk_size)
            ]

        if len(chunks) == 1:
            all_scores = _run_nnlinplayer_chunk(layout, chunks[0], env=child_env)
        else:
            max_workers = (
                min(effective_limit, len(chunks))
                if effective_limit > 0
                else len(chunks)
            )
            with ThreadPoolExecutor(max_workers=max_workers) as pool:
                futures = [
                    pool.submit(_run_nnlinplayer_chunk, layout, chunk, child_env)
                    for chunk in chunks
                ]
                all_scores = []
                for future in futures:
                    all_scores.extend(future.result())

        thresholds_by_pseudo: dict[str, tuple[tuple[float, float], ...] | None] = {}
        results: dict[tuple[str, str], tuple[float, float | None]] = {}
        for key, start, count in slices:
            _, pseudo = key
            core_scores = all_scores[start:start + count]
            pred = sum(core_scores) / count
            thalf = netmhcstabpan_half_life(pred)
            if pseudo not in thresholds_by_pseudo:
                thresholds_by_pseudo[pseudo] = load_netmhcstabpan_thresholds(
                    layout.threshold_dir, pseudo
                )
            rank = netmhcstabpan_percentile_rank(pred, thresholds_by_pseudo[pseudo])
            results[key] = (thalf, rank)
        return results

    def _resolve_direct_pseudosequences(
            self,
            alleles: Sequence[str],
            allele_cli_names: dict[str, str] | None = None) -> dict[str, str] | None:
        layout = self._nnlinplayer_layout
        assert layout is not None
        pseudos = load_netmhcstabpan_pseudosequences(layout.mhc_pseudo)
        resolved: dict[str, str] = {}
        for allele in alleles:
            native = self._cli_allele_name(allele, allele_cli_names)
            pseq = pseudos.get(native)
            if pseq is None:
                return None
            resolved[allele] = pseq
        return resolved

    def _predict_binding_predictions_for_alleles(
            self,
            peptides,
            alleles,
            allele_cli_names=None):
        if not self._can_use_direct_nnlinplayer():
            return super()._predict_binding_predictions_for_alleles(
                peptides=peptides,
                alleles=alleles,
                allele_cli_names=allele_cli_names,
            )

        self._check_peptide_inputs(peptides)
        allele_list = list(alleles)
        allele_to_pseudo = self._resolve_direct_pseudosequences(
            allele_list, allele_cli_names
        )
        if allele_to_pseudo is None:
            return super()._predict_binding_predictions_for_alleles(
                peptides=peptides,
                alleles=alleles,
                allele_cli_names=allele_cli_names,
            )

        unique_peptides = _unique_in_order(peptides)
        unique_pseudos = _unique_in_order(allele_to_pseudo[a] for a in allele_list)
        unique_pairs = [
            (pep, pseq) for pseq in unique_pseudos for pep in unique_peptides
        ]
        scored = self._score_unique_pairs_nnlinplayer(unique_pairs)
        method_name = self._canonical_predictor_name()

        binding_predictions = [
            BindingPrediction(
                source_sequence_name="seq",
                offset=0,
                peptide=peptide,
                allele=allele,
                affinity=None,
                score=scored[(peptide, allele_to_pseudo[allele])][0],
                percentile_rank=scored[(peptide, allele_to_pseudo[allele])][1],
                prediction_method_name=method_name,
            )
            for allele in allele_list
            for peptide in peptides
        ]
        results = BindingPredictionCollection(
            self._apply_rank_calibrator(binding_predictions)
        )
        self._check_results(results, peptides=peptides, alleles=alleles)
        return results

    def predict_pairs(self, peptides, alleles=None, skip_unsupported=False):
        if not self._can_use_direct_nnlinplayer():
            return super().predict_pairs(
                peptides, alleles=alleles, skip_unsupported=skip_unsupported
            )

        peptide_list, allele_list = self._check_pair_inputs(peptides, alleles)
        if not peptide_list:
            return []

        unique_alleles = _unique_in_order(allele_list)
        if skip_unsupported:
            allele_cli_names, unsupported = (
                self._partition_supported_allele_cli_names(unique_alleles)
            )
            if unsupported:
                logger.warning(
                    "Skipping %d unsupported allele(s) for %s: %s",
                    len(unsupported), self.program_name, unsupported)
        else:
            allele_cli_names = self._resolve_supported_allele_cli_names(
                unique_alleles
            )
            unsupported = []
        skipped = set(unsupported)
        supported_alleles = [
            allele for allele in unique_alleles if allele not in skipped
        ]
        if not supported_alleles:
            return [None] * len(peptide_list)

        allele_to_pseudo = self._resolve_direct_pseudosequences(
            supported_alleles, allele_cli_names
        )
        if allele_to_pseudo is None:
            return super().predict_pairs(
                peptides, alleles=alleles, skip_unsupported=skip_unsupported
            )

        unique_pairs = _unique_in_order(
            (pep, allele_to_pseudo[allele])
            for pep, allele in zip(peptide_list, allele_list)
            if allele not in skipped
        )
        scored = self._score_unique_pairs_nnlinplayer(unique_pairs)
        method_name = self._canonical_predictor_name()
        pred_kind = self._default_pred_kind()
        pred_version = self._resolved_predictor_version()
        model_identity = self._resolved_model_identity()

        pair_preds: dict[tuple[str, str], BindingPrediction] = {}
        for pep, allele in zip(peptide_list, allele_list):
            if allele in skipped or (pep, allele) in pair_preds:
                continue
            thalf, rank = scored[(pep, allele_to_pseudo[allele])]
            pair_preds[(pep, allele)] = BindingPrediction(
                source_sequence_name="seq",
                offset=0,
                peptide=pep,
                allele=allele,
                affinity=None,
                score=thalf,
                percentile_rank=rank,
                prediction_method_name=method_name,
            )

        converted = self._apply_rank_calibrator(
            BindingPredictionCollection(list(pair_preds.values())).to_preds(
                kind=pred_kind,
                predictor_version=pred_version,
                model_identity=model_identity,
            )
        )
        by_pair = {(pred.peptide, pred.allele): pred for pred in converted}
        results: list[PeptideResult | None] = []
        for pep, allele in zip(peptide_list, allele_list):
            if allele in skipped:
                results.append(None)
            else:
                results.append(PeptideResult(preds=(by_pair[(pep, allele)],)))
        return results


_ORIG_STABPAN_COLLECT = NetMHCstabpan.run_commands_and_collect_predictions
