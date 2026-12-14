"""Phase-3 figures (dataviz skill; same validated palette as scripts/fig_phase2.py; one y-axis per panel).

1. ``flux_validation_bess``: MCEq/BESS ratio of the vertical mu+ + mu- flux per BESS bin, Norikura and Tsukuba panels;
   baseline as line + markers, BESS total error as a gray band around 1, gate tolerance +-20 % dashed, spread of the
   sensitivity variants (interaction models, atmosphere, modulation; not H3a / no-cutoff) as a light band.
2. ``flux_sites_altitude``: integral vertical intensity I(>1 GeV/c) vs altitude for several cutoffs (sequential blue,
   light = low cutoff), sites as labeled markers (baseline model).

Usage: python scripts/fig_phase3.py --validation-run runs/<id> [--sites-run runs/<id>]
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from provenance import save_fig  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID, BAND = "#191919", "#666666", "#e6e6e6", "#d9d9d9"
SEQ = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]   # ordinal blue ramp, steps 250/400/550/700 (validated --ordinal)
LABELS = {"tulcan": "Tulcán", "usfq_cumbaya": "USFQ", "quito_lago": "Quito", "riobamba": "Riobamba",
          "cuenca": "Cuenca", "loja": "Loja", "huancayo": "Huancayo", "chacaltaya": "Chacaltaya"}
SPREAD_VARIANTS = ("int_DPMJETIII193", "int_EPOSLHC", "int_QGSJETII04", "int_SIBYLL23E", "atm_USStd", "atm_MSIS00",
                   "GSF_SC24avg")


def _style(ax):
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TEXT2)
    ax.tick_params(colors=TEXT2)


def fig_validation(run_dir):
    rows = list(csv.DictReader(open(Path(run_dir) / "validation.csv")))
    sites = [("norikura", "BESS Norikura (2770 m, 742 g/cm², R_C 11.2 GV)"),
             ("tsukuba", "BESS Tsukuba (30 m, 1030 g/cm², R_C 11.4 GV)")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, (site, title) in zip(axes, sites):
        _style(ax)
        b = [r for r in rows if r["site"] == site and r["variant"] == "baseline"]
        p = np.sqrt(np.array([float(r["p_lo"]) * float(r["p_hi"]) for r in b]))
        ratio = np.array([float(r["ratio"]) for r in b])
        err = np.array([float(r["bess_err"]) / float(r["bess_tot"]) for r in b])
        var = np.array([[float(r["ratio"]) for r in rows if r["site"] == site and r["variant"] == v]
                        for v in SPREAD_VARIANTS])
        ax.fill_between(p, 1 - err, 1 + err, color=BAND, lw=0, label="BESS: error total (1σ)")
        ax.fill_between(p, np.minimum(var.min(0), ratio), np.maximum(var.max(0), ratio), color=BLUE, alpha=0.15,
                        lw=0, label="MCEq: rango de variantes")
        ax.plot(p, ratio, "-o", color=BLUE, lw=2, ms=4, mec="white", mew=0.8, label="MCEq base / BESS")
        for y in (0.8, 1.2):
            ax.axhline(y, color=ORANGE, lw=1.2, ls="--")
        ungated = [float(r["p_hi"]) for r in b if r["gated"] != "True"]
        if ungated:
            ax.axvspan(p.min() * 0.9, max(ungated), color=GRID, alpha=0.6, lw=0)
        ax.text(0.62, 1.27, "fuera de la\ncompuerta", fontsize=8, color=TEXT2, va="top")
        ax.axhline(1.0, color=TEXT2, lw=0.8)
        ax.set_xscale("log")
        ax.set_title(title, fontsize=10, color=TEXT, loc="left")
        ax.set_xlabel("p (GeV/c)", color=TEXT)
    axes[0].set_ylabel("flujo vertical μ⁺+μ⁻: MCEq / BESS", color=TEXT)
    axes[0].set_ylim(0.6, 1.4)
    axes[1].text(1.02, 1.2, "±20 %\n(compuerta)", transform=axes[1].get_yaxis_transform(), color=ORANGE, fontsize=8,
                 va="center")
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    return fig


def fig_sites(run_dir):
    mp = list(csv.DictReader(open(Path(run_dir) / "map.csv")))
    sites = list(csv.DictReader(open(Path(run_dir) / "sites.csv")))
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    _style(ax)
    for color, cut in zip(SEQ, (0.0, 6.0, 12.35, 17.0)):
        r = sorted((float(m["alt_m"]), float(m["I_gt1"])) for m in mp if float(m["cutoff_GV"]) == cut)
        a, i = zip(*r)
        lab = "sin corte geomagnético (piso de MCEq, ~2.8 GV)" if cut == 0 else f"R_C = {cut:g} GV"
        ax.plot(a, i, color=color, lw=2, label=lab)
    for s in sites:
        a, i = float(s["alt_m"]), float(s["I_gt1"])
        ax.plot(a, i, "o", ms=8, color=ORANGE, mec="white", mew=1.5, zorder=4)
        off = {"quito_lago": (-30, 9), "tulcan": (7, 2), "riobamba": (7, -12)}.get(s["site"], (5, -11))
        ax.annotate(LABELS.get(s["site"], s["site"]), (a, i), xytext=off, textcoords="offset points",
                    fontsize=8, color=TEXT)
    ax.plot([], [], "o", ms=8, color=ORANGE, mec="white", label="sitios (R_C propio, IGRF-14 2027.0)")
    ax.set_xlabel("altitud (m s. n. m., atmósfera BK_USStd)", color=TEXT)
    ax.set_ylabel("I(p > 1 GeV/c)  (m⁻² s⁻¹ sr⁻¹)", color=TEXT)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    return fig


def fig_directions(run_dir):
    rows = list(csv.DictReader(open(Path(run_dir) / "directions.csv")))
    zs = sorted({float(r["zenith_deg"]) for r in rows if float(r["zenith_deg"]) > 0})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for ax in (a1, a2):
        _style(ax)
        ax.set_xticks(range(0, 360, 45), ["N", "NE", "E", "SE", "S", "SO", "O", "NO"])
        ax.set_xlim(-15, 330)
        ax.set_xlabel("acimut de llegada (desde dónde viene el muon)", color=TEXT)
    vert = [r for r in rows if float(r["zenith_deg"]) == 0]
    for color, Z in zip(SEQ, zs):
        rz = sorted((r for r in rows if float(r["zenith_deg"]) == Z), key=lambda r: float(r["azimuth_deg"]))
        az = [float(r["azimuth_deg"]) for r in rz]
        a1.plot(az, [float(r["R_C_GV"]) for r in rz], "-o", color=color, lw=2, ms=5, mec="white", label=f"Z = {Z:g}°")
        a2.plot(az, [float(r["I_gt1"]) / float(r["I_gt1_vertical_cutoff"]) for r in rz], "-o", color=color, lw=2,
                ms=5, mec="white", label=f"Z = {Z:g}°")
    if vert:
        a1.axhline(float(vert[0]["R_C_GV"]), color=TEXT2, lw=1, ls="--")
        a1.text(0.99, float(vert[0]["R_C_GV"]), "vertical", color=TEXT2, fontsize=8, va="bottom", ha="right",
                transform=a1.get_yaxis_transform())
    a2.axhline(1.0, color=TEXT2, lw=0.8)
    a1.set_ylabel("R_C (GV)", color=TEXT)
    a2.set_ylabel("I(p > 1 GeV/c): corte propio / corte vertical", color=TEXT)
    a1.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    return fig


def fig_miniical(run_dir, ref="refs_pending/pethuraj2026_miniical_tables.csv"):
    rows = list(csv.DictReader(open(Path(run_dir) / "compare.csv")))
    refl = [l for l in open(ref) if l.strip() and not l.startswith("#")]
    rr = list(csv.DictReader(refl))
    tot = np.array([float(r["flux_mup"]) + float(r["flux_mum"]) for r in rr])
    e_p, e_m = np.array([float(r["err_mup"]) for r in rr]), np.array([float(r["err_mum"]) for r in rr])
    rel_q = np.hypot(e_p, e_m) / tot          # mu+ and mu- errors uncorrelated
    rel_l = (e_p + e_m) / tot                 # fully correlated (systematics shared by both charges): upper bound
    p = np.sqrt(np.array([float(r["p_lo_GeVc"]) * float(r["p_hi_GeVc"]) for r in rr]))
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    _style(ax)
    ax.fill_between(p, 1 - rel_l, 1 + rel_l, color="#ececec", lw=0, label="mini-ICAL: error μ⁺ y μ⁻ correlacionados (1σ)")
    ax.fill_between(p, 1 - rel_q, 1 + rel_q, color=BAND, lw=0, label="mini-ICAL: error μ⁺ y μ⁻ independientes (1σ)")
    specs = [("cutoff_17GV", "MCEq, corte 17 GV (el del sitio)", BLUE, "o"),
             ("cutoff_12.35GV", "MCEq, corte 12.35 GV (USFQ)", ORANGE, "s"),
             ("no_geomag_cutoff", "MCEq, sin corte geomagnético (piso)", AQUA, "^")]
    for name, lab, color, mk in specs:
        g = [r for r in rows if r["variant"] == name]
        ax.plot(p, [float(r["ratio_tot"]) for r in g], "-" + mk, color=color, lw=1.8, ms=5, mec="white", label=lab)
    ax.axhline(1.0, color=TEXT2, lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("p (GeV/c)", color=TEXT)
    ax.set_ylabel("flujo vertical μ⁺+μ⁻: MCEq / mini-ICAL", color=TEXT)
    ax.set_title("mini-ICAL, Madurai (150 m, R_C 17 GV) — comparación, no compuerta", fontsize=10, color=TEXT,
                 loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.tight_layout()
    return fig


def _three_sites(sites):
    """The categorical palette has 3 validated hues (BLUE, ORANGE, AQUA); more sites would need new hues (dataviz)."""
    if len(sites) > 3:
        raise ValueError(f"at most 3 sites per figure (palette of 3 hues); got {len(sites)}: {sites}")
    return sites


def fig_secular(run_dir):
    """R_C(t) and I(>1 GeV/c)(t)/I(ref) per site (IGRF-14 1950-2030, fixed modulation); two panels, one y-axis each."""
    rows = list(csv.DictReader(open(Path(run_dir) / "secular.csv")))
    sites = _three_sites(list(dict.fromkeys(r["site"] for r in rows)))
    colors = dict(zip(sites, (BLUE, ORANGE, AQUA)))
    marks = dict(zip(sites, ("o", "s", "^")))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for ax in (a1, a2):
        _style(ax)
    for k in sites:
        g = [r for r in rows if r["site"] == k]
        t = [float(r["epoch_year"]) for r in g]
        kw = dict(color=colors[k], lw=1.8, ms=5, mec="white", label=LABELS.get(k, k))
        a1.plot(t, [float(r["R_C_GV"]) for r in g], "-" + marks[k], **kw)
        a2.plot(t, [float(r["I_gt1_over_ref"]) for r in g], "-" + marks[k], **kw)
    a2.axhline(1.0, color=TEXT2, lw=0.8)
    ref = rows[0]["ref_epoch"]
    a1.set_ylabel("R_C vertical (GV), IGRF-14", color=TEXT)
    a2.set_ylabel(f"I(p > 1 GeV/c) / I({float(ref):g})", color=TEXT)
    for ax in (a1, a2):
        ax.set_xlabel("época", color=TEXT)
        ax.axvspan(2025, 2030, color=BAND, alpha=0.5, lw=0)
    a1.text(2027.5, 0.02, "SV", transform=a1.get_xaxis_transform(), ha="center", color=TEXT2, fontsize=8)
    a1.legend(frameon=False, fontsize=8)
    a1.set_title("Corte vertical (DGRF hasta 2020; 2025–2030 con variación secular)", color=TEXT, fontsize=9, loc="left")
    a2.set_title("Flujo vertical de muones, modulación solar fija (prom. ciclo 24)", color=TEXT, fontsize=9, loc="left")
    fig.tight_layout()
    return fig


def fig_solar(run_dir):
    """Monthly GSF modulation potential phi (top) and I(>1 GeV/c)/I(SC24 average) per site (bottom); shared time axis."""
    rows = list(csv.DictReader(open(Path(run_dir) / "solar.csv")))
    sites = _three_sites(list(dict.fromkeys(r["site"] for r in rows)))
    colors = dict(zip(sites, (BLUE, ORANGE, AQUA)))
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True, gridspec_kw=dict(height_ratios=(1, 1.6)))
    for ax in (a1, a2):
        _style(ax)
    g0 = [r for r in rows if r["site"] == sites[0]]
    t0 = [int(r["year"]) + (int(r["month"]) - 0.5) / 12 for r in g0]
    a1.plot(t0, [float(r["phi_MV"]) for r in g0], color=TEXT2, lw=1.4)
    a1.set_ylabel("φ (MV), GSF", color=TEXT)
    for k in sites:
        g = [r for r in rows if r["site"] == k]
        t = [int(r["year"]) + (int(r["month"]) - 0.5) / 12 for r in g]
        a2.plot(t, [float(r["I_gt1_over_SC24avg"]) for r in g], color=colors[k], lw=1.8,
                label=f"{LABELS.get(k, k)} (R_C {float(g[0]['R_C_GV']):.2f} GV)")
    a2.axhline(1.0, color=TEXT2, lw=0.8)
    a2.set_ylabel("I(p > 1 GeV/c) / I(prom. ciclo 24)", color=TEXT)
    a2.set_xlabel("año", color=TEXT)
    a2.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%d"))
    a2.legend(frameon=False, fontsize=8)
    a1.set_title("Modulación solar mensual (campo de fuerza de GSF 2026.1); corte geomagnético fijo (2025.0)",
                 color=TEXT, fontsize=9, loc="left")
    fig.tight_layout()
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--validation-run")
    ap.add_argument("--sites-run")
    ap.add_argument("--directions-run")
    ap.add_argument("--miniical-run")
    ap.add_argument("--secular-run")
    ap.add_argument("--solar-run")
    args = ap.parse_args(argv)
    if args.validation_run:
        fig = fig_validation(args.validation_run)
        pdf, _ = save_fig(fig, "flux_validation_bess", Path(args.validation_run).name,
                          [str(Path(args.validation_run) / "validation.csv")])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    if args.sites_run:
        fig = fig_sites(args.sites_run)
        pdf, _ = save_fig(fig, "flux_sites_altitude", Path(args.sites_run).name,
                          [str(Path(args.sites_run) / f) for f in ("map.csv", "sites.csv")])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    if args.directions_run:
        fig = fig_directions(args.directions_run)
        pdf, _ = save_fig(fig, "flux_directions_usfq", Path(args.directions_run).name,
                          [str(Path(args.directions_run) / "directions.csv")])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    if args.miniical_run:
        fig = fig_miniical(args.miniical_run)
        pdf, _ = save_fig(fig, "flux_compare_miniical", Path(args.miniical_run).name,
                          [str(Path(args.miniical_run) / "compare.csv"), "refs_pending/pethuraj2026_miniical_tables.csv"])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    if args.secular_run:
        fig = fig_secular(args.secular_run)
        pdf, _ = save_fig(fig, "flux_secular", Path(args.secular_run).name, [str(Path(args.secular_run) / "secular.csv")])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    if args.solar_run:
        fig = fig_solar(args.solar_run)
        pdf, _ = save_fig(fig, "flux_solar_modulation", Path(args.solar_run).name, [str(Path(args.solar_run) / "solar.csv")])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
