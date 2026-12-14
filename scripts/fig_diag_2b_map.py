"""Diagnostic figure (not a validation): OTSO vertical R_C map around the phase-2b points (IGRF-12, 2015.0) with the
SmartShea2019 Table 1B values (refs/, read-only) and the deltas R_C(map) − R_ref at the 9 points.

dataviz skill: magnitude → one sequential hue (reference palette blue ramp, steps 100 → 650); text in text inks;
points labelled directly (9 marks, one series, no legend box needed).

Usage: python scripts/fig_diag_2b_map.py --map-run runs/20261201-1141_diag-2b-map_8af3e32
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

from provenance import save_fig  # noqa: E402

RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0f4a96"]   # blue 100..650
TEXT, TEXT2 = "#191919", "#666666"
REF = Path("refs/smartshea2019_table1b_ecuador.csv")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--map-run", required=True)
    args = ap.parse_args(argv)
    run = Path(args.map_run)
    rows = list(csv.DictReader(open(run / "otso_cutoffs.csv")))
    lats = sorted({float(r["lat_deg"]) for r in rows})
    lons = sorted({float(r["lon_deg"]) % 360.0 for r in rows})
    Z = np.full((len(lats), len(lons)), np.nan)
    for r in rows:
        Z[lats.index(float(r["lat_deg"])), lons.index(float(r["lon_deg"]) % 360.0)] = float(r["R_C_GV"])
    ref_lines = [ln for ln in open(REF) if ln.strip() and not ln.startswith("#")]
    ref = [(float(r["lat_deg"]), float(r["lon_E_deg"]), float(r["R_C_GV"])) for r in csv.DictReader(ref_lines)]

    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    cmap = LinearSegmentedColormap.from_list("blue_seq", RAMP)
    lon_w = [lo - 360.0 for lo in lons]                       # plot in degrees east, negative = west
    m = ax.pcolormesh(lon_w, lats, Z, cmap=cmap, shading="nearest")
    cs = ax.contour(lon_w, lats, Z, levels=np.arange(11.8, 13.0, 0.2), colors="white", linewidths=0.8)
    ax.clabel(cs, fmt="%.1f", fontsize=7, colors="white")
    for la, lo, Rref in ref:
        i, j = lats.index(la), lons.index(lo)
        d = Z[i, j] - Rref
        ax.plot(lo - 360.0, la, "o", ms=8, mfc="white", mec=TEXT, mew=1.2, zorder=4)
        ax.annotate(f"S&S {Rref:.2f}\nOTSO {Z[i, j]:.2f}\nΔ {d:+.2f}", (lo - 360.0, la), xytext=(6, 4),
                    textcoords="offset points", fontsize=7, color=TEXT, zorder=5,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    cb = fig.colorbar(m, ax=ax, pad=0.02)
    cb.set_label("R_C vertical (GV), OTSO, IGRF-12 2015.0", color=TEXT2)
    cb.outline.set_visible(False)
    ax.set_xlabel("longitud (°E)", color=TEXT2)
    ax.set_ylabel("latitud geodésica (°)", color=TEXT2)
    ax.set_title("Diagnóstico 2b: mapa de R_C (OTSO, malla de 1°) frente a Smart & Shea 2019, Tabla 1B",
                 fontsize=9, color=TEXT, loc="left")
    ax.tick_params(colors=TEXT2)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.tight_layout()
    out = save_fig(fig, "diag_2b_otso_map", run.name, data_files=[str(run / "otso_cutoffs.csv"), str(REF)])
    fig.savefig(Path(out[0]).with_suffix(".png"), dpi=160)        # preview, as scripts/fig_phase2.py
    return out


if __name__ == "__main__":
    print(main())
