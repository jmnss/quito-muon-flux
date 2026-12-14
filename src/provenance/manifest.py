"""Run manifests (docs/rigor.md): every run writes runs/<run_id>/manifest.json."""
from __future__ import annotations

import datetime as _dt
import hashlib
import importlib.metadata as _md
import json
import platform
import resource
import subprocess
from pathlib import Path

PACKAGES = ("numpy", "scipy", "ppigrf", "matplotlib", "sympy", "PyYAML", "MCEq", "crflux", "globalsplinefit", "h5py")


def _git(*args: str) -> str | None:
    try:
        return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None


def git_commit() -> str | None:
    return _git("rev-parse", "HEAD")


def git_dirty_files(exclude: Path | None = None) -> list[str] | None:
    """Changed or untracked paths (relative to the repo top); paths under ``exclude`` (the run's own dir) ignored."""
    try:   # not via _git(): .strip() would eat the leading space of the first porcelain line ("XY path")
        out = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], capture_output=True,
                             text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None
    top = _git("rev-parse", "--show-toplevel")
    excl = Path(exclude).resolve() if exclude is not None else None
    files = []
    for line in out.splitlines():
        rel = line[3:].split(" -> ")[-1].strip('"')
        path = Path(top) / rel
        if excl is not None and (path.resolve() == excl or excl in path.resolve().parents):
            continue
        files.append(rel)
    return files


def git_dirty(exclude: Path | None = None) -> bool | None:
    """True if the work tree has changes; paths under ``exclude`` (the run's own output dir) are ignored."""
    files = git_dirty_files(exclude)
    return None if files is None else bool(files)


def git_state(exclude: Path | None = None) -> dict:
    """``{"commit", "dirty"}`` now. Call it before computing and pass it to ``write_manifest(start_state=...)``,
    so commits made while a run is in progress are not recorded as the run's commit (review 2026-12-01)."""
    files = git_dirty_files(exclude)
    state = {"commit": git_commit(), "dirty": None if files is None else bool(files)}
    if files:
        state["dirty_files"] = files      # only when dirty (review 2026-12-03, item 3)
    return state


def git_branch() -> str | None:
    return _git("rev-parse", "--abbrev-ref", "HEAD")


def package_versions() -> dict:
    versions: dict[str, str | None] = {"python": platform.python_version()}
    for name in PACKAGES:
        try:
            versions[name] = _md.version(name)
        except _md.PackageNotFoundError:
            versions[name] = None
    return versions


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_run_id(topic: str) -> str:
    """Run id ``YYYYMMDD-HHMM_<topic>_<hash7>`` (CLAUDE.md)."""
    commit = git_commit() or "0000000"
    stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M")
    return f"{stamp}_{topic}_{commit[:7]}"


def write_manifest(run_dir: Path, *, command: str, config: dict, physics: dict, outputs: list[str],
                   inputs: list[Path] = (), status: str = "ok", notes: str = "",
                   wall_time_s: float | None = None, seed: int | None = None,
                   start_state: dict | None = None) -> Path:
    """Write ``run_dir/manifest.json`` with every field of docs/rigor.md (``None`` → ``null`` if not applicable).

    ``git_commit``/``git_dirty`` are the state at the start of the run when ``start_state`` (from ``git_state``) is
    given, else the state now; ``git_at_end`` is always the state now. ``peak_rss_MB`` is this process;
    ``peak_rss_children_MB`` is the largest single waited-for child process (e.g. a worker), not their sum."""
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    peak_rss_MB = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024  # Linux: ru_maxrss in KiB
    peak_rss_children_MB = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024
    end_state = git_state(exclude=run_dir)
    start = start_state if start_state is not None else end_state
    manifest = {
        "run_id": run_dir.name,
        "git_commit": start["commit"],
        "git_dirty": start["dirty"],
        "git_dirty_files": start.get("dirty_files", []),
        "git_at_end": end_state,
        "branch": git_branch(),
        "command": command,
        "config": config,
        "packages": package_versions(),
        "physics": physics,
        "seed": seed,
        "inputs_sha256": {str(p): sha256_file(Path(p)) for p in inputs},
        "outputs": list(outputs),
        "wall_time_s": wall_time_s,
        "peak_rss_MB": peak_rss_MB,
        "peak_rss_children_MB": peak_rss_children_MB,
        "status": status,
        "notes": notes,
    }
    path = run_dir / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2, default=str))
    return path
