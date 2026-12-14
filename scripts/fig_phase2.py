"""Phase-2 figures (dataviz skill: categorical slots 1-3 of the reference palette, validated all-pairs; marker
shape as secondary encoding because slots 2-3 are < 3:1 on white).

1. ``fig_sites_cutoff``: vertical cutoff per site (IGRF-14, one epoch): penumbra R_L–R_U as a line, R_C as a filled
   circle, Störmer R_S as a hollow diamond; optional LAGO/ARTI values (SarmientoCano2022 Table 1, p. 9; IGRF13-2019,
   cutoff definition not stated) as squares, for comparison only.
2. ``fig_phase2b``: R_C − R_ref at the Smart & Shea (2019) grid points, with the approved ±0.1 GV band.

Usage: python scripts/fig_phase2.py --sites-run runs/<id> --grid-run runs/<id> [--epoch 2027.0]
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from provenance import save_fig  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
# ARTI (SarmientoCano2022, Table 1, p. 9): comparison values, not validation (epoch/definition differ)
ARTI = {"quito_lago": 12.2, "chacaltaya": 11.6}
LABELS = {"tulcan": "Tulcán", "usfq_cumbaya": "USFQ Cumbayá", "quito_lago": "Quito (LAGO UIO)",
          "riobamba": "Riobamba", "cuenca": "Cuenca", "loja": "Loja", "huancayo": "Huancayo (Perú)",
          "chacaltaya": "Chacaltaya (Bolivia)"}


def _rows(run_dir):
    return list(csv.DictReader(open(Path(run_dir) / "cutoffs.csv")))


def _style(ax):
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(TEXT2)
    ax.tick_params(colors=TEXT2, length=0)


def fig_sites(run_dir, epoch):
    rows = [r for r in _rows(run_dir) if float(r["epoch_year"]) == epoch]
    rows.sort(key=lambda r: -float(r["lat_deg"]))            # north at the top
    fig, ax = plt.subplots(figsize=(7.0, 0.42 * len(rows) + 1.4))
    _style(ax)
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        RU, RL, RC, RS = (float(r[k]) for k in ("R_U_GV", "R_L_GV", "R_C_GV", "R_S_GV"))
        ax.plot([RL, RU], [y, y], color=BLUE, lw=2, solid_capstyle="round", zorder=2)
        ax.plot(RC, y, "o", ms=8, color=BLUE, mec="white", mew=1.5, zorder=4,
                label="Trazado IGRF-14: R_C (línea: penumbra R_L–R_U)" if i == 0 else None)
        ax.plot(RS, y, "D", ms=7, mfc="white", mec=ORANGE, mew=2, zorder=3,
                label="Störmer (dipolo centrado)" if i == 0 else None)
        if r["point"] in ARTI:
            ax.plot(ARTI[r["point"]], y, "s", ms=7, color=AQUA, mec="white", mew=1.5, zorder=3,
                    label="LAGO/ARTI 2022 (IGRF13-2019; comparación)" if r["point"] == "quito_lago" else None)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{LABELS.get(r['point'], r['point'])}  ({float(r['lat_deg']):+.2f}°)" for r in rows][::-1],
                       color=TEXT)
    ax.set_xlabel("Rigidez de corte vertical (GV)", color=TEXT)
    ax.set_title(f"Rigidez de corte vertical en sitios andinos — época {epoch:g}", color=TEXT, loc="left", fontsize=11)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.06), ncol=1, frameon=False, fontsize=8, labelcolor=TEXT)
    fig.tight_layout()
    return fig


def fig_grid(run_dir):
    rows = _rows(run_dir)
    fig, ax = plt.subplots(figsize=(7.0, 0.42 * len(rows) + 1.4))
    _style(ax)
    ax.axvspan(-0.1, 0.1, color=GRID, zorder=0, label="Tolerancia aprobada ±0.1 GV")
    ax.axvline(0, color=TEXT2, lw=0.8)
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot(float(r["delta_GV"]), y, "o", ms=8, color=BLUE, mec="white", mew=1.5, zorder=3)
        ax.annotate(f"{float(r['R_C_GV']):.2f} vs {float(r['R_ref_GV']):.2f}", (float(r["delta_GV"]), y),
                    xytext=(8, 0), textcoords="offset points", va="center", fontsize=7, color=TEXT2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{float(r['lat_deg']):+.0f}°, {float(r['lon_deg']):.0f}°E" for r in rows][::-1], color=TEXT)
    ax.set_xlabel("R_C (este trabajo) − R_C (Smart & Shea 2019)  [GV]", color=TEXT)
    ax.set_title("Validación 2b: IGRF-12, época 2015, malla de Smart & Shea", color=TEXT, loc="left", fontsize=11)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.06), frameon=False, fontsize=8, labelcolor=TEXT)
    fig.tight_layout()
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sites-run")
    ap.add_argument("--grid-run")
    ap.add_argument("--epoch", type=float, default=2027.0)
    args = ap.parse_args(argv)
    out = []
    if args.sites_run:
        f = fig_sites(args.sites_run, args.epoch)
        out += save_fig(f, f"sites_cutoff_{args.epoch:g}", Path(args.sites_run).name,
                        [str(Path(args.sites_run) / "cutoffs.csv")])
        f.savefig(Path(out[0]).with_suffix(".png"), dpi=160)
    if args.grid_run:
        f = fig_grid(args.grid_run)
        out += save_fig(f, "phase2b_smartshea", Path(args.grid_run).name, [str(Path(args.grid_run) / "cutoffs.csv")])
        f.savefig(Path(out[-2]).with_suffix(".png"), dpi=160)
    for p in out:
        print(p)


if __name__ == "__main__":
    main()
