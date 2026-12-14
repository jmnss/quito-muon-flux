"""Phase-2c figures (dataviz skill; validated palette of scripts/fig_phase3.py; one y-axis per panel).

1. ``cutoff_flux_kp_<site>``: vertical R_C (left) and I(p > 1 GeV/c)/I(quiet, internal field only) (right) against UTC
   for each Kp (ordinal blue ramp: light = quiet, dark = disturbed); internal-field-only R_C as a gray dashed line.
2. ``flux_change_scales_usfq``: one horizontal axis, I(p > 1 GeV/c) relative to each effect's own reference, as a
   min–max range per effect at USFQ (altitude across the Ecuador sites, monthly solar modulation 2008–2025, secular
   change of the cutoff 1950–2025, geomagnetic activity Kp 0–6 with T89c). Single series: no legend; each row is
   labeled with its reference and run.

Usage: python scripts/fig_phase2c.py --storm-run runs/<flux_storm run> [--scales]
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig_phase3 import BLUE, GRID, LABELS, SEQ, TEXT, TEXT2, _style  # noqa: E402

from provenance import save_fig  # noqa: E402

KP_COLORS = {0.0: SEQ[0], 3.0: SEQ[2], 6.0: SEQ[3]}      # ordinal ramp (validated --ordinal in fig_phase3)
KP_MARKS = {0.0: "o", 3.0: "s", 6.0: "^"}


def _hour(utc):
    h = utc.split("T")[1]
    return int(h[:2]) + int(h[3:5]) / 60


def fig_kp(storm_csv, site):
    rows = [r for r in csv.DictReader(open(storm_csv)) if r["site"] == site]
    kps = sorted({float(r["kp"]) for r in rows})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for ax in (a1, a2):
        _style(ax)
    for kp in kps:
        g = sorted((r for r in rows if float(r["kp"]) == kp), key=lambda r: _hour(r["utc"]))
        x = [_hour(r["utc"]) for r in g]
        kw = dict(color=KP_COLORS.get(kp, SEQ[1]), lw=2, ms=8, mec="white", marker=KP_MARKS.get(kp, "o"),
                  label=f"Kp {kp:g} (T89c, iopt {g[0].get('iopt', '') or ''})".replace(" (T89c, iopt )", " (T89c)"))
        a1.plot(x, [float(r["R_C_GV"]) for r in g], **kw)
        a2.plot(x, [float(r["I_gt1_over_internal_only"]) for r in g], **kw)
    rq = float(rows[0]["R_C_internal_only_GV"])
    a1.axhline(rq, color=TEXT2, lw=1, ls="--")
    a1.text(0.01, rq, f" solo campo interno: {rq:.2f} GV", color=TEXT2, fontsize=8, va="bottom",
            transform=a1.get_yaxis_transform())
    a2.axhline(1.0, color=TEXT2, lw=0.8)
    for ax in (a1, a2):
        ax.set_xlabel("hora UTC (2027-03-21)", color=TEXT)
        ax.set_xticks([0, 6, 12, 18])
    a1.set_ylabel("R_C vertical (GV)", color=TEXT)
    a2.set_ylabel("I(p > 1 GeV/c) / I(solo campo interno)", color=TEXT)
    a1.legend(frameon=False, fontsize=8)
    name = LABELS.get(site, site)
    a1.set_title(f"{name}: corte con IGRF-14 (2027.0) + Tsyganenko T89c", color=TEXT, fontsize=9, loc="left")
    a2.set_title(f"{name}: flujo vertical de muones (MCEq, modulación fija)", color=TEXT, fontsize=9, loc="left")
    fig.tight_layout()
    return fig


def fig_scales(entries):
    """entries: list of (label, lo, hi, note). Horizontal min–max ranges on a single axis."""
    fig, ax = plt.subplots(figsize=(9, 0.8 + 0.75 * len(entries)))
    _style(ax)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.grid(axis="y", visible=False)
    for i, (label, lo, hi, note) in enumerate(entries):
        y = len(entries) - 1 - i
        ax.plot([lo, hi], [y, y], color=BLUE, lw=6, solid_capstyle="round")
        ax.plot([lo, hi], [y, y], "o", color=BLUE, ms=8, mec="white")
        ax.text(hi, y + 0.22, f"  {lo:.3f}–{hi:.3f}", color=TEXT, fontsize=8, va="bottom", ha="right")
        ax.text(min(e[1] for e in entries) - 0.004, y - 0.3, note, color=TEXT2, fontsize=7, va="top", ha="left")
    ax.axvline(1.0, color=TEXT2, lw=0.8)
    ax.set_yticks(range(len(entries)))
    ax.set_yticklabels([e[0] for e in reversed(entries)], color=TEXT, fontsize=9)
    ax.set_ylim(-0.8, len(entries) - 0.4)
    ax.set_xlabel("I(p > 1 GeV/c) relativo a la referencia de cada efecto", color=TEXT)
    ax.set_title("USFQ (Cumbayá): escala de cada efecto sobre el flujo vertical de muones (MCEq)", color=TEXT,
                 fontsize=9, loc="left")
    fig.tight_layout()
    return fig


ECUADOR = ("usfq_cumbaya", "quito_lago", "tulcan", "riobamba", "cuenca", "loja")


def scales_entries(sites_run, solar_run, secular_run, storm_run, site="usfq_cumbaya"):
    """(label, lo, hi, note) per effect, each read from its run (no hand-typed numbers)."""
    sites = {r["site"]: float(r["I_gt1"]) for r in csv.DictReader(open(Path(sites_run) / "sites.csv"))}
    alt = [sites[k] / sites[site] for k in ECUADOR if k in sites]
    sol = [float(r["I_gt1_over_SC24avg"]) for r in csv.DictReader(open(Path(solar_run) / "solar.csv"))
           if r["site"] == site]
    sec = [(float(r["epoch_year"]), float(r["I_gt1_over_ref"])) for r in csv.DictReader(open(Path(secular_run) / "secular.csv"))
           if r["site"] == site and 1950.0 <= float(r["epoch_year"]) <= 2025.0]
    sto = [float(r["I_gt1_over_internal_only"]) for r in csv.DictReader(open(Path(storm_run) / "storm.csv")) if r["site"] == site]
    return [
        ("Altitud (6 sitios de Ecuador)", min(alt), max(alt), f"ref.: USFQ, 2320 m; run {Path(sites_run).name}"),
        ("Modulación solar mensual 2008–2025", min(sol), max(sol), f"ref.: promedio del ciclo 24; run {Path(solar_run).name}"),
        ("Variación secular del corte 1950–2025", min(v for _, v in sec), max(v for _, v in sec),
         f"ref.: 2025.0; run {Path(secular_run).name}"),
        ("Actividad geomagnética Kp 0–6 (T89c)", min(sto), max(sto),
         f"ref.: solo campo interno 2027.0; 4 horas UTC; run {Path(storm_run).name}"),
    ]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--storm-run", required=True)
    ap.add_argument("--sites", nargs="+", default=None)
    ap.add_argument("--scales", nargs=3, metavar=("SITES_RUN", "SOLAR_RUN", "SECULAR_RUN"), default=None)
    args = ap.parse_args(argv)
    if args.scales:
        ent = scales_entries(*args.scales, args.storm_run)
        fig = fig_scales(ent)
        ins = [str(Path(args.scales[0]) / "sites.csv"), str(Path(args.scales[1]) / "solar.csv"),
               str(Path(args.scales[2]) / "secular.csv"), str(Path(args.storm_run) / "storm.csv")]
        pdf, _ = save_fig(fig, "flux_change_scales_usfq", Path(args.storm_run).name, ins)
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
        print(pdf)
        for e in ent:
            print(e)
    storm_csv = Path(args.storm_run) / "storm.csv"
    sites = args.sites or list(dict.fromkeys(r["site"] for r in csv.DictReader(open(storm_csv))))
    for site in sites:
        fig = fig_kp(storm_csv, site)
        pdf, _ = save_fig(fig, f"cutoff_flux_kp_{site}", Path(args.storm_run).name, [str(storm_csv)])
        fig.savefig(pdf.with_suffix(".png"), dpi=150)
        print(pdf)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
