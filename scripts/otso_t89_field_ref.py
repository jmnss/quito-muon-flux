"""Reference field values from OTSO (independent code) for the T89c test of phase 2c (docs/NOTES.md, "Fase 2c").

Runs in ``.venv-otso``::

  PYTHONPATH=src .venv-otso/bin/python scripts/otso_t89_field_ref.py --out tests/data/otso_t89c_field_2027.csv

OTSO ``magfield``: internal "Custom Gauss" with the IGRF-14 coefficients read by OUR reader at the epoch (same
as scripts/otso_crosscheck.py), external "TSY89c" with Kp → iopt by OTSO (IOPT = min(round(Kp) + 1, 7)),
input and output in GEO Cartesian (Re). Writes total B and B with externalmag="NONE"; the difference is the
external part. Points: radii 1.5–8 Re in several directions, three Kp values, two UTC times.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main(argv=None):
    from otso_crosscheck import custom_gauss_lists
    from OTSO import magfield
    import numpy as np
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--epoch", type=float, default=2027.0)
    args = ap.parse_args(argv)
    g, h, N = custom_gauss_lists(args.epoch, None)
    dirs = []
    for lat in (-40.0, 0.0, 30.0):
        for lon in (0.0, 90.0, 180.0, 270.0):
            la, lo = np.radians(lat), np.radians(lon)
            dirs.append((np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)))
    pts = [[float(r * d[0]), float(r * d[1]), float(r * d[2])] for r in (1.5, 3.0, 5.0, 8.0) for d in dirs]
    times = [(2027, 3, 21, 0), (2027, 6, 21, 15)]
    rows = []
    for (Y, M, D, H) in times:
        for kp in (0.0, 3.0, 6.0):
            out = {}
            for ext in ("TSY89c", "NONE"):
                res = magfield(Locations=pts, geomagnetic_params={"kp": kp},
                               datetime_params={"year": Y, "month": M, "day": D, "hour": H, "minute": 0, "second": 0},
                               magfield_params={"internalmag": "Custom Gauss", "externalmag": ext},
                               coordinate_params={"inputcoord": "GEO", "coordout": "GEO"},
                               computation_params={"corenum": 1, "Verbose": False},
                               custom_field_params={"g": g, "h": h, "max_degree": N})
                df = res[0].sort_index()
                out[ext] = df
            cols = list(out["NONE"].columns)
            for i, p in enumerate(pts):
                bt = out["TSY89c"].iloc[i]
                bi = out["NONE"].iloc[i]
                rows.append([f"{Y:04d}-{M:02d}-{D:02d}T{H:02d}:00:00", kp, *p, *[float(bt[c]) for c in cols[-3:]],
                             *[float(bi[c]) for c in cols[-3:]]])
    hdr = ["utc", "kp", "x_Re", "y_Re", "z_Re", "Bx_tot", "By_tot", "Bz_tot", "Bx_int", "By_int", "Bz_int"]
    with open(args.out, "w", newline="") as fh:
        fh.write(f"# OTSO magfield (GEO in/out), Custom Gauss IGRF-14 epoch {args.epoch} degree {N}, TSY89c; "
                 f"columns as printed by OTSO: {cols}\n")
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {args.out}; OTSO columns {cols}")


if __name__ == "__main__":
    main()
