"""A0-poster versions (print size, text >= 22 pt) of the directional figures; same data and palette as fig_directional.py.

poster_skymaps     R_C maps, IGRF-14 and centred dipole, and their ratio (OTSO, dR 0.01 GV, Z <= 60 deg).
poster_ns_zenith   dR_NS vs zenith: lines = OTSO (dR 0.01 GV); open markers = our tracer (dR 0.05 GV); Störmer formula.
poster_multipoles  dR_NS at Z = 60 deg by field model: truncations (OTSO); eccentric dipole (our tracer, dR 0.05 GV).
poster_muons       A_NS (> 1 GeV/c): range over the GSF models (band), baseline (line), H3a models as thin lines.
JMN delegated P2-P4 on 2026-12-13 (docs/NOTES.md).
"""
from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import Normalize, TwoSlopeNorm  # noqa: E402

_s = importlib.util.spec_from_file_location("fd", Path(__file__).with_name("fig_directional.py"))
fd = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fd)

R = Path("runs")
OTSO = R / "20261204-0212_otso-skymap-fine-usfq_a09ed8b"
OTSO_IGRF, OTSO_DIP = (OTSO / f"otso_skymap_{k}_ours_dR0.01.csv" for k in ("igrf", "dipole"))
OURS_IGRF = R / "20261207-1717_cutoff-directions-usfq-stop5_16cc7d3/cutoffs.csv"
OURS_DIP = R / "20261207-1843_cutoff-directions-dipole-usfq-stop5_66278f0/cutoffs.csv"
STORMER = R / "20261203-2032_feasibility-ew_c438571/stormer_vs_igrf.csv"
TRUNC = R / "20261205-2147_otso-degree-truncation-usfq_b628a7d/truncation.csv"
ECC = R / "20261209-0227_cutoff-eccentric-usfq_610bfe4/cutoffs.csv"
MODELS = R / "20261208-0243_model-spread-asym-usfq-stop5_0fc203a/asymmetry_by_model.csv"
BASELINE = "SIBYLL23D+GSF2026.1"
GREY = "#9a9a9a"


def ns(tab, z):
    return tab[(z, 0.0)] - tab[(z, 180.0)]


def stormer_table(path=STORMER):
    with open(path) as fh:
        return {(float(r["zenith_deg"]), float(r["azimuth_deg"]) % 360.0): float(r["R_Stormer_GV"])
                for r in csv.DictReader(fh)}


def multipole_values(zenith=60.0):
    """[(label, dR_NS in GV)] at one zenith, in the order plotted."""
    with open(TRUNC) as fh:
        tr = {int(r["degree"]): float(r["dR_NS_GV"]) for r in csv.DictReader(fh) if float(r["zenith_deg"]) == zenith}
    return [("centred dipole", tr[1]), ("eccentric dipole", ns(fd.read_rc(ECC), zenith)),
            ("IGRF, degree ≤ 2", tr[2]), ("IGRF, degree ≤ 3", tr[3]), ("IGRF, degree ≤ 4", tr[4]),
            ("IGRF-14, full", tr[13])]


def muon_tables(column="I_gt1"):
    """{model: {Z: (A_IGRF, A_dipole)}} in %."""
    out = {}
    with open(MODELS) as fh:
        for r in csv.DictReader(fh):
            if r["column"] == column:
                out.setdefault(r["model"], {})[float(r["zenith_deg"])] = (100 * float(r["A_NS_igrf"]),
                                                                         100 * float(r["A_NS_dipole"]))
    return out


def _clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=fd.GRID, lw=1.5)
    ax.set_axisbelow(True)


def skymaps(zmax=60.0):
    cut = lambda t: {k: v for k, v in t.items() if k[0] <= zmax}   # noqa: E731
    zi, ai, Vi = fd._grid(cut(fd.read_rc(OTSO_IGRF)))
    zd, ad, Vd = fd._grid(cut(fd.read_rc(OTSO_DIP)))
    if not (np.array_equal(zi, zd) and np.array_equal(ai, ad)):
        raise ValueError("grids differ")
    rel = 100 * (Vi / Vd - 1)
    lim = float(np.abs(rel).max())
    norm = Normalize(min(Vi.min(), Vd.min()), max(Vi.max(), Vd.max()))
    fig = plt.figure(figsize=(30.5, 9.6), layout="constrained")
    axs = [fig.add_subplot(1, 3, i, projection="polar") for i in (1, 2, 3)]
    ms = [fd._polar(a, zi, ai, V, c, n, "") for a, V, c, n in
          ((axs[0], Vi, fd.SEQ, norm), (axs[1], Vd, fd.SEQ, norm), (axs[2], rel, fd.DIV, TwoSlopeNorm(0, -lim, lim)))]
    for a, t in zip(axs, ("IGRF-14", "Centred dipole", "IGRF-14 relative to dipole")):
        a.set_title(t, fontsize=32, color=fd.TEXT, loc="center", pad=22)
        a.tick_params(axis="x", labelsize=30, pad=8)
        a.tick_params(axis="y", labelsize=22)
        a.set_yticks([30, 60], ["30°", "60°"], color=fd.TEXT)
    for m, a, lab in ((ms[1], axs[:2], "cutoff rigidity $R_C$ (GV)"), (ms[2], axs[2], "change in $R_C$ (%)")):
        cb = fig.colorbar(m, ax=a, shrink=0.85, pad=0.03)
        cb.set_label(lab, fontsize=28, color=fd.TEXT, labelpad=18)
        cb.ax.tick_params(labelsize=24)
    return fig


def ns_zenith():
    oi, od = fd.read_rc(OTSO_IGRF), fd.read_rc(OTSO_DIP)
    ui, ud, st = fd.read_rc(OURS_IGRF), fd.read_rc(OURS_DIP), stormer_table()
    z = [15.0, 30.0, 45.0, 60.0]
    fig, ax = plt.subplots(figsize=(15, 8.6), layout="constrained")
    for lab, tab, mine, c, ls, mk in (("IGRF-14, traced", oi, ui, fd.BLUE, "-", "o"),
                                      ("centred dipole, traced", od, ud, fd.ORANGE, "--", "s"),
                                      ("Störmer formula", st, None, fd.AQUA, ":", None)):
        y = [ns(tab, q) for q in z]
        ax.plot(z, y, ls=ls, color=c, lw=5)
        if mine:
            ax.plot(z, [ns(mine, q) for q in z], ls="none", marker=mk, ms=17, mfc="white", mec=c, mew=3.5)
        dy = 0 if mine else -28   # keep the Störmer labels below the zero line
        ax.annotate(f"{y[-1]:+.1f} GV".replace("-", "−"), (z[-1], y[-1]), xytext=(20, 10 + dy), textcoords="offset points",
                    fontsize=30, weight="bold", color=fd.TEXT, va="center")
        ax.annotate(lab, (z[-1], y[-1]), xytext=(20, -22 + dy), textcoords="offset points", fontsize=23, color=fd.TEXT2,
                    va="center")
    ax.axhline(0, color=fd.TEXT2, lw=1.2)
    _clean(ax)
    ax.set_xlim(12, 85)
    ax.set_ylim(-1.6, 8.2)
    ax.set_xticks(z, [f"{q:g}°" for q in z])
    ax.set_xlabel("zenith angle", color=fd.TEXT)
    ax.set_ylabel("$R_C$(north) − $R_C$(south) (GV)", color=fd.TEXT)
    return fig


def multipoles():
    vals = multipole_values()
    fig, ax = plt.subplots(figsize=(15, 7.4), layout="constrained")
    y = np.arange(len(vals))[::-1]
    ax.barh(y, [v for _, v in vals], height=0.62, color=[fd.ORANGE] * 2 + [fd.BLUE] * 4)
    for q, (lab, v) in zip(y, vals):
        ax.text(v + 0.1, q, f"{v:+.1f} GV", va="center", fontsize=28, weight="bold", color=fd.TEXT)
    ax.set_yticks(y, [lab for lab, _ in vals], color=fd.TEXT, fontsize=26)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 8.8)
    ax.grid(axis="x", color=fd.GRID, lw=1.5)
    ax.set_axisbelow(True)
    ax.set_xlabel("$R_C$(north) − $R_C$(south) at 60° zenith (GV)", color=fd.TEXT)
    return fig


def muons():
    t = muon_tables()
    gsf, h3a = [m for m in t if "GSF" in m], [m for m in t if "H3a" in m]
    z = sorted(t[BASELINE])
    fig, ax = plt.subplots(figsize=(15, 8.2), layout="constrained")
    for i, (lab, c, ls) in enumerate((("IGRF-14 cutoffs", fd.BLUE, "-"), ("centred-dipole cutoffs", fd.ORANGE, "--"))):
        lo, hi = ([f(t[m][q][i] for m in gsf) for q in z] for f in (min, max))
        ax.fill_between(z, lo, hi, color=c, alpha=0.28, lw=0)
        for m in h3a:
            ax.plot(z, [t[m][q][i] for q in z], color=GREY, lw=2.5, ls=":")
        y = [t[BASELINE][q][i] for q in z]
        ax.plot(z, y, color=c, ls=ls, lw=5, marker="os"[i], ms=14, mec="white", mew=2)
        ax.annotate(lab, (z[-1], y[-1]), xytext=(20, 8), textcoords="offset points", fontsize=25, color=fd.TEXT,
                    va="center")
    ym = min(t[m][60.0][0] for m in h3a)
    ax.annotate("H3a primaries (dotted)", (60, ym), xytext=(20, -6), textcoords="offset points", fontsize=23,
                color=fd.TEXT2, va="center")
    _clean(ax)
    ax.set_xlim(12, 85)
    ax.set_ylim(0, 3.2)
    ax.set_xticks(z, [f"{q:g}°" for q in z])
    ax.set_xlabel("zenith angle", color=fd.TEXT)
    ax.set_ylabel("muon asymmetry $A_{NS}$ (%)", color=fd.TEXT)
    return fig


def main():
    from provenance import save_fig
    plt.rcParams.update({"font.size": 26, "font.family": "sans-serif", "axes.edgecolor": fd.TEXT2, "xtick.color": fd.TEXT,
                         "ytick.color": fd.TEXT, "pdf.fonttype": 42})
    for name, f, data in (("poster_skymaps", skymaps, [OTSO_IGRF, OTSO_DIP]),
                          ("poster_ns_zenith", ns_zenith, [OTSO_IGRF, OTSO_DIP, OURS_IGRF, OURS_DIP, STORMER]),
                          ("poster_multipoles", multipoles, [TRUNC, ECC]), ("poster_muons", muons, [MODELS])):
        print(save_fig(f(), name, data[0].parent.name, [str(d) for d in data])[0])


if __name__ == "__main__":
    main()
