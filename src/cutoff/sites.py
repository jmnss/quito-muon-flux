"""Site loader. Coordinates live only in config/sites.yaml (values provided by JMN)."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
FIELDS = ("name", "lat_deg", "lon_deg", "alt_m", "source")
NUMERIC = ("lat_deg", "lon_deg", "alt_m")


@dataclass(frozen=True)
class Site:
    key: str
    name: str
    lat_deg: float   # geodetic WGS84
    lon_deg: float   # east-positive
    alt_m: float     # site altitude (datum: see config/sites.yaml notes)
    source: str


def resolve_sites_path(path: str | Path = "config/sites.yaml") -> Path:
    """Path actually read by ``load_site`` (relative paths fall back to the repo root)."""
    path = Path(path)
    if not path.is_absolute() and not path.exists():
        path = REPO_ROOT / path
    return path.resolve()


def load_site(key: str, path: str | Path = "config/sites.yaml") -> Site:
    """Load one site; ``ValueError`` if a field is missing or still ``NEEDS_USER_INPUT``."""
    path = resolve_sites_path(path)
    sites = yaml.safe_load(path.read_text()) or {}
    if key not in sites:
        raise KeyError(f"site {key!r} not in {path}")
    entry = sites[key] or {}
    for f in FIELDS:
        v = entry.get(f)
        if v is None or (isinstance(v, str) and "NEEDS_USER_INPUT" in v):
            raise ValueError(f"site {key!r}: field {f!r} is missing or NEEDS_USER_INPUT in {path}")
    for f in NUMERIC:
        if not isinstance(entry[f], (int, float)) or isinstance(entry[f], bool):
            raise ValueError(f"site {key!r}: field {f!r} must be numeric, got {entry[f]!r}")
    return Site(key=key, name=str(entry["name"]), lat_deg=float(entry["lat_deg"]), lon_deg=float(entry["lon_deg"]),
                alt_m=float(entry["alt_m"]), source=str(entry["source"]))
