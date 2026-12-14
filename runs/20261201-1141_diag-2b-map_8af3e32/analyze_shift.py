"""Exploratory diagnostic (2026-12-01, not a validation): given an OTSO R_C map on a 1-degree grid (IGRF-12 2015),
find the uniform (dlat, dlon) shift that best reproduces SmartShea2019 Table 1B, by bilinear interpolation.
Usage: python analyze_shift.py <otso_cutoffs.csv> <refs/smartshea2019_table1b_ecuador.csv>
"""
import csv
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

rows = list(csv.DictReader(open(sys.argv[1])))
lats = sorted({float(r["lat_deg"]) for r in rows})
lons = sorted({float(r["lon_deg"]) % 360.0 for r in rows})
Z = np.full((len(lats), len(lons)), np.nan)
for r in rows:
    Z[lats.index(float(r["lat_deg"])), lons.index(float(r["lon_deg"]) % 360.0)] = float(r["R_C_GV"])
assert not np.isnan(Z).any(), "missing grid points"
f = RegularGridInterpolator((lats, lons), Z)

ref_lines = [ln for ln in open(sys.argv[2]) if ln.strip() and not ln.startswith("#")]
ref = [(float(r["lat_deg"]), float(r["lon_E_deg"]), float(r["R_C_GV"])) for r in csv.DictReader(ref_lines)]
P = np.array([[a, b] for a, b, _ in ref])
R = np.array([c for *_, c in ref])

def resid(dlat, dlon):
    return f(P + [dlat, dlon]) - R

r0 = resid(0.0, 0.0)
print("zero shift: residuals (OTSO map - S&S):", np.round(r0, 3), "rms", round(float(np.sqrt(np.mean(r0**2))), 3))
best = None
for dlat in np.arange(-1.5, 1.5001, 0.05):
    for dlon in np.arange(-3.0, 3.0001, 0.05):
        rr = resid(dlat, dlon)
        rms = float(np.sqrt(np.mean(rr**2)))
        if best is None or rms < best[0]:
            best = (rms, dlat, dlon, rr)
print(f"best uniform shift: dlat = {best[1]:+.2f} deg, dlon = {best[2]:+.2f} deg, rms = {best[0]:.3f} GV")
print("residuals at best shift:", np.round(best[3], 3), "max |res|", round(float(np.abs(best[3]).max()), 3))
for (a, b, c), rr in zip(ref, best[3]):
    print(f"  ({a:+.0f}, {b:.0f}): S&S {c:.2f}  map at shifted point {c + rr:.2f}")
