"""Inputs for the per-site flux run: cutoffs from a tracer run and the GSF solar-modulation table."""
import csv
from pathlib import Path

import numpy as np


def read_site_cutoffs(cutoffs_csv, epoch_year: float) -> dict:
    """{site: R_C_GV} for one epoch of a ``scripts/cutoff_points.py --sites`` run."""
    out = {}
    with open(cutoffs_csv) as f:
        for r in csv.DictReader(f):
            if abs(float(r["epoch_year"]) - epoch_year) < 1e-9:
                out[r["point"]] = float(r["R_C_GV"])
    if not out:
        raise ValueError(f"epoch {epoch_year} not in {cutoffs_csv}")
    return out


def gsf_phi_table(version: str = "2026.1") -> dict:
    """{year: array of 12 monthly force-field potentials phi [MV]} from the globalsplinefit data of ``version``."""
    import globalsplinefit
    path = Path(globalsplinefit.__file__).parent / "data" / version / "solar_modulation.dat"
    tab = {}
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        tab[int(parts[0])] = np.array([float(x) for x in parts[1:13]])
    return tab


def phi_extreme_months(tab: dict, year_from: int, year_to: int):
    """((year, month, phi_min), (year, month, phi_max)) over the inclusive year range (NaN months skipped)."""
    cells = [(y, m + 1, v) for y in range(year_from, year_to + 1) for m, v in enumerate(tab[y]) if np.isfinite(v)]
    return min(cells, key=lambda c: c[2]), max(cells, key=lambda c: c[2])


def month_interval(year: int, month: int) -> tuple:
    """GSF time interval (start inclusive, end exclusive) covering one month."""
    end = (year + 1) * 100 + 1 if month == 12 else year * 100 + month + 1
    return (year * 100 + month, end)


def read_direction_cutoffs(cutoffs_csv, site: str, epoch_year: float) -> dict:
    """{(zenith_deg, azimuth_deg): R_C_GV} for one site and epoch of a ``cutoff_points.py --directions`` run
    (point names are ``site`` for the vertical and ``site_Z.._A..`` for oblique arrivals)."""
    out = {}
    with open(cutoffs_csv) as f:
        for r in csv.DictReader(f):
            name = r["point"]
            if (name == site or name.startswith(site + "_Z")) and abs(float(r["epoch_year"]) - epoch_year) < 1e-9:
                out[(float(r["zenith_deg"]), float(r["azimuth_deg"]))] = float(r["R_C_GV"])
    if not out:
        raise ValueError(f"no rows for {site} at {epoch_year} in {cutoffs_csv}")
    return out
