"""Poster figures of the directional geomagnetic shielding at USFQ (IGRF-14 vs traced centred dipole, 2027.0).

(a) ``directional_cutoff_skymaps``: polar maps of R_C (IGRF, traced dipole; shared sequential scale) and the field
    effect R_C(IGRF)/R_C(dipole) − 1 (diverging blue↔red, gray zero). Azimuth = arrival-from, clockwise from N.
(b) ``directional_axis_differences``: ΔR_NS and ΔR_EW vs zenith for IGRF traced, dipole traced, Störmer formula.
(c) ``directional_muon_asymmetry``: A_NS = (I_S − I_N)/(I_S + I_N) vs zenith (MCEq; IGRF vs dipole cutoffs).
Palette: reference slots blue/orange/aqua (dataviz validator: all checks pass; contrast WARN → direct labels and
distinct markers), blue sequential ramp, blue↔red diverging. Saved with provenance.save_fig.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = LinearSegmentedColormap.from_list("blue_seq", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
DIV = LinearSegmentedColormap.from_list("blue_red", ["#1b64be", "#84b9f3", "#efefef", "#f39a9b", "#c62f30"])


def read_rc(path):
    """``{(Z, Az): R_C}`` from an OTSO skymap CSV (Zenith, Azimuth, 'Rc [GV]') or a cutoff_points.py cutoffs.csv."""
    out = {}
    with open(path) as fh:
        rd = csv.DictReader(fh)
        otso = "Rc [GV]" in rd.fieldnames
        for r in rd:
            z, a, rc = ((r["Zenith"], r["Azimuth"], r["Rc [GV]"]) if otso
                        else (r["zenith_deg"], r["azimuth_deg"], r["R_C_GV"]))
            out[(float(z), float(a) % 360.0)] = float(rc)
    return out


def _grid(tab):
    zs = sorted({k[0] for k in tab if k[0] > 0})
    azs = sorted({k[1] for k in tab if k[0] > 0})
    V = np.array([[tab[(z, a)] for a in azs] for z in zs])
    if (0.0, 0.0) in tab:
        zs = [0.0] + zs
        V = np.vstack([np.full(len(azs), tab[(0.0, 0.0)]), V])
    return np.array(zs), np.array(azs), V


def _edges(c, periodic=False):
    c = np.asarray(c, float)
    if periodic:
        step = c[1] - c[0]
        return np.append(c - step / 2, c[-1] + step / 2)
    mid = (c[1:] + c[:-1]) / 2
    return np.concatenate([[max(0.0, c[0] - (mid[0] - c[0]))], mid, [c[-1] + (c[-1] - mid[-1])]])


def _polar(ax, zs, azs, V, cmap, norm, title):
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    m = ax.pcolormesh(np.radians(_edges(azs, True)), _edges(zs), V, cmap=cmap, norm=norm, shading="flat",
                      edgecolors="white", linewidth=0.3)
    ax.set_xticks(np.radians([0, 90, 180, 270]), ["N", "E", "S", "W"], color=TEXT)
    ax.set_yticks([15, 30, 45, 60, 75][: max(1, int(zs.max() // 15))])
    ax.set_yticklabels([f"{v}°" for v in [15, 30, 45, 60, 75][: max(1, int(zs.max() // 15))]], color=TEXT2,
                       fontsize=7)
    ax.set_ylim(0, _edges(zs)[-1])
    ax.set_rlabel_position(202.5)   # zenith labels along SSW, away from the N/E/S/W letters
    ax.grid(color=GRID, lw=0.6)
    ax.set_title(title, fontsize=10, color=TEXT, loc="left", pad=14)
    return m


def fig_skymaps(igrf, dipole):
    zi, ai, Vi = _grid(igrf)
    zd, ad, Vd = _grid(dipole)
    if not (np.array_equal(zi, zd) and np.array_equal(ai, ad)):
        raise ValueError("IGRF and dipole grids differ")
    lo, hi = min(Vi.min(), Vd.min()), max(Vi.max(), Vd.max())
    rel = 100 * (Vi / Vd - 1)
    lim = max(abs(rel.min()), abs(rel.max()))
    fig = plt.figure(figsize=(14, 5.0), layout="constrained")
    ax1, ax2, ax3 = (fig.add_subplot(1, 3, i, projection="polar") for i in (1, 2, 3))
    norm = matplotlib.colors.Normalize(lo, hi)
    m1 = _polar(ax1, zi, ai, Vi, SEQ, norm, "R_C, IGRF-14 (traced, OTSO)")
    _polar(ax2, zd, ad, Vd, SEQ, norm, "R_C, centred dipole (traced, OTSO)")
    m3 = _polar(ax3, zi, ai, rel, DIV, TwoSlopeNorm(0.0, -lim, lim), "IGRF / dipole − 1")
    c1 = fig.colorbar(m1, ax=[ax1, ax2], shrink=0.75, pad=0.04)
    c1.set_label("R_C (GV)", color=TEXT)
    c3 = fig.colorbar(m3, ax=ax3, shrink=0.75, pad=0.04)
    c3.set_label("field effect (%)", color=TEXT)
    fig.get_layout_engine().set(w_pad=0.25, wspace=0.12)
    fig.text(0.01, 0.01, "Radius = zenith angle; azimuth = arrival direction (from), clockwise from geographic N.",
             fontsize=7, color=TEXT2)
    return fig


def spread_labels(y, gap):
    """Label heights for the values ``y``: same order, at least ``gap`` apart; crowded labels are centred on their mean."""
    def low(c):
        return sum(y[i] for i in c) / len(c) - (len(c) - 1) / 2 * gap
    clusters = []
    for i in sorted(range(len(y)), key=lambda i: y[i]):
        clusters.append([i])
        while len(clusters) > 1 and low(clusters[-1]) - (low(clusters[-2]) + (len(clusters[-2]) - 1) * gap) < gap:
            last = clusters.pop()
            clusters[-1] += last
    out = list(y)
    for c in clusters:
        for n, i in enumerate(c):
            out[i] = low(c) + n * gap
    return out


def fig_axis_differences(igrf, dipole, stormer):
    zs = sorted({k[0] for k in igrf if k[0] > 0})
    series = [("IGRF-14 (traced)", igrf, BLUE, "o", "-"), ("centred dipole (traced)", dipole, ORANGE, "s", "--"),
              ("Störmer formula (no Earth)", stormer, AQUA, "^", ":")]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharex=True)
    for ax, (pair, (a, b), title) in zip(axes, [("NS", (0.0, 180.0), "ΔR_NS = R(from N) − R(from S)"),
                                               ("EW", (90.0, 270.0), "ΔR_EW = R(from E) − R(from W)")]):
        ys = [[tab[(z, a)] - tab[(z, b)] for z in zs] for _, tab, *_ in series]
        for (label, _, col, mk, ls), y in zip(series, ys):
            ax.plot(zs, y, ls=ls, marker=mk, color=col, lw=2, ms=6, mec="white", mew=0.8, label=label)
        span = max(0.0, *map(max, ys)) - min(0.0, *map(min, ys))
        for y, y_label in zip(ys, spread_labels([y[-1] for y in ys], 0.06 * span)):
            ax.annotate(f"{y[-1]:+.2f}", (zs[-1], y_label), xytext=(6, 0), textcoords="offset points", fontsize=8,
                        color=TEXT, va="center")
        ax.axhline(0, color=TEXT2, lw=0.8)
        ax.grid(axis="y", color=GRID, lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_title(title, fontsize=10, color=TEXT, loc="left")
        ax.set_xlabel("zenith angle (deg)", color=TEXT)
        ax.set_ylabel("GV", color=TEXT)
        ax.set_xlim(0, max(zs) + 10)
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")  # right panel: lower curves, no overlap
    fig.tight_layout()
    return fig


def spread_by_zenith(model_rows, column, key):
    """{Z: (min, max)} in % of ``key`` over models, from model_spread_asymmetry.py asymmetry_by_model.csv rows."""
    out = {}
    for r in model_rows:
        if r["column"] != column:
            continue
        z, v = float(r["zenith_deg"]), 100 * float(r[key])
        lo, hi = out.get(z, (v, v))
        out[z] = (min(lo, v), max(hi, v))
    return out


def fig_muon_asymmetry(rows, model_rows=None):
    """Baseline A_NS lines; with ``model_rows``, a shaded min–max band over MCEq models behind each line."""
    cols = [("I_gt0p3", "I(>0.3 GeV/c)"), ("I_gt1", "I(>1 GeV/c)")]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, (col, title) in zip(axes, cols):
        rr = sorted((r for r in rows if r["column"] == col), key=lambda r: float(r["zenith_deg"]))
        z = [float(r["zenith_deg"]) for r in rr]
        for key, label, colr, mk, ls in (("A_NS_igrf", "IGRF-14 cutoffs", BLUE, "o", "-"),
                                         ("A_NS_dipole", "dipole cutoffs (traced)", ORANGE, "s", "--")):
            y = [100 * float(r[key]) for r in rr]
            if model_rows:
                sp = spread_by_zenith(model_rows, col, key)
                zb = sorted(sp)
                n_models = len({r["model"] for r in model_rows})
                ax.fill_between(zb, [sp[q][0] for q in zb], [sp[q][1] for q in zb], color=colr, alpha=0.18, lw=0,
                                label=f"range over {n_models} MCEq models" if key == "A_NS_igrf" else None)
            ax.plot(z, y, ls=ls, marker=mk, color=colr, lw=2, ms=6, mec="white", mew=0.8, label=label)
            ax.annotate(f"{y[-1]:+.1f} %", (z[-1], y[-1]), xytext=(6, 0), textcoords="offset points", fontsize=8,
                        color=TEXT, va="center")
        ax.axhline(0, color=TEXT2, lw=0.8)
        ax.grid(axis="y", color=GRID, lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_title(f"A_NS = (I_S − I_N)/(I_S + I_N), {title}", fontsize=9, color=TEXT, loc="left")
        ax.set_xlabel("zenith angle (deg)", color=TEXT)
        ax.set_xlim(0, max(z) + 12)
    axes[0].set_ylabel("%", color=TEXT)
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")  # right panel: lower curves, no overlap
    fig.tight_layout()
    return fig


def main(argv=None):
    from provenance import save_fig
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--skymap-igrf", required=True, help="OTSO skymap CSV or cutoffs.csv (IGRF)")
    ap.add_argument("--skymap-dipole", required=True)
    ap.add_argument("--igrf", required=True, help="cutoffs.csv, our tracer, IGRF")
    ap.add_argument("--dipole", required=True, help="cutoffs.csv, our tracer, --internal dipole")
    ap.add_argument("--stormer", required=True, help="stormer_vs_igrf.csv")
    ap.add_argument("--compare-run", required=True, help="compare_directional.py run dir (muon_asymmetry.csv)")
    ap.add_argument("--skymap-run-id", required=True)
    ap.add_argument("--model-spread-run", default=None,
                    help="model_spread_asymmetry.py run dir: adds directional_muon_asymmetry_models (band)")
    args = ap.parse_args(argv)
    st = {}
    with open(args.stormer) as fh:
        for r in csv.DictReader(fh):
            st[(float(r["zenith_deg"]), float(r["azimuth_deg"]) % 360.0)] = float(r["R_Stormer_GV"])
    out = []
    f = fig_skymaps(read_rc(args.skymap_igrf), read_rc(args.skymap_dipole))
    out.append(save_fig(f, "directional_cutoff_skymaps", args.skymap_run_id,
                        [args.skymap_igrf, args.skymap_dipole])[0])
    f = fig_axis_differences(read_rc(args.igrf), read_rc(args.dipole), st)
    out.append(save_fig(f, "directional_axis_differences", Path(args.compare_run).name,
                        [args.igrf, args.dipole, args.stormer])[0])
    rows = list(csv.DictReader(open(Path(args.compare_run) / "muon_asymmetry.csv")))
    f = fig_muon_asymmetry(rows)
    out.append(save_fig(f, "directional_muon_asymmetry", Path(args.compare_run).name,
                        [str(Path(args.compare_run) / "muon_asymmetry.csv")])[0])
    if args.model_spread_run:
        mpath = Path(args.model_spread_run) / "asymmetry_by_model.csv"
        f = fig_muon_asymmetry(rows, list(csv.DictReader(open(mpath))))
        out.append(save_fig(f, "directional_muon_asymmetry_models", Path(args.model_spread_run).name,
                            [str(Path(args.compare_run) / "muon_asymmetry.csv"), str(mpath)])[0])
    for p in out:
        print(p)


if __name__ == "__main__":
    main()
