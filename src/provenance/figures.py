"""Figures with a sibling metadata JSON (docs/rigor.md)."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

from .manifest import git_commit, git_dirty


def figures_dir() -> Path:
    """``$FIGURES_DIR`` if set, else ``figures/`` in the current working directory."""
    return Path(os.environ.get("FIGURES_DIR", "figures"))


def save_fig(fig, name: str, run_id: str, data_files: list[str] = ()) -> tuple[Path, Path]:
    """Save ``<figures>/<name>.pdf`` and ``<figures>/<name>.json`` (run_id, commit, script, data files)."""
    out = figures_dir()
    pdf = out / f"{name}.pdf"
    meta = out / f"{name}.json"
    commit, dirty = git_commit(), git_dirty(exclude=out)   # state of the code: figures are outputs, not code
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf)
    meta.write_text(json.dumps({
        "run_id": run_id,
        "git_commit": commit,
        "git_dirty": dirty,
        "script": os.path.abspath(sys.argv[0]) if sys.argv and sys.argv[0] else None,
        "data_files": list(data_files),
    }, indent=2))
    return pdf, meta
