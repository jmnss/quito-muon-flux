"""provenance package: run manifests and figure metadata (docs/rigor.md)."""
from .figures import save_fig
from .manifest import git_state, make_run_id, write_manifest

__all__ = ["make_run_id", "save_fig", "write_manifest"]
