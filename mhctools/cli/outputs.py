"""Validate CLI destinations and publish a set of completed output files."""

from contextlib import ExitStack, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory


def validate_output_paths(inputs, outputs):
    """Check named CLI paths before prediction, including existing hard links."""
    seen = {
        name: Path(path).resolve()
        for name, path in inputs.items()
        if path is not None and str(path).strip()
    }
    for name, path in outputs.items():
        if path is None:
            continue
        if not str(path).strip():
            raise ValueError(f"{name} must be a non-empty file path")
        target = Path(path).resolve()
        for option, other in seen.items():
            if target == other or (target.exists() and other.exists() and target.samefile(other)):
                raise ValueError(f"{name} must be a different file from {option}")
        if not target.parent.is_dir():
            raise ValueError(
                f"Missing output directory for {name}: {target.parent} (target: {target})"
            )
        if target.exists() and not target.is_file():
            raise ValueError(f"{name} must be a regular file: {target}")
        seen[name] = target


@contextmanager
def staged_outputs(*paths):
    """Write beside each destination, preserving filenames for compression.

    Replace each file atomically after serialization. If a later replacement
    fails, roll back earlier ones. Separate file renames cannot be crash-atomic.
    """
    with ExitStack() as stack:
        staged = {}
        for path in paths:
            if path is None:
                continue
            if not str(path).strip():
                raise ValueError("Output path must be non-empty")
            target = Path(path).resolve()
            directory = stack.enter_context(TemporaryDirectory(dir=target.parent))
            staged[path] = Path(directory) / Path(path).name
        yield staged

        with ExitStack() as rollback:
            for i, (path, temporary) in enumerate(staged.items()):
                target = Path(path).resolve()
                backup = None
                if target.exists():
                    temporary.chmod(target.stat().st_mode & 0o777)
                    if i + 1 < len(staged):
                        backup = temporary.with_name(".previous" if temporary.name != ".previous" else ".old")
                        backup.hardlink_to(target)
                temporary.replace(target)
                if backup is not None:
                    rollback.callback(backup.replace, target)
                else:
                    rollback.callback(target.unlink)
            rollback.pop_all()
