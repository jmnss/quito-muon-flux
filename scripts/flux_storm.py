"""Vertical muon flux during geomagnetic activity (phase 2c): MCEq with the T89c cutoffs R_C(Kp, UT).

Inputs: a ``cutoff_points.py --external T89 --kp ... --utc ...`` run and an internal-field-only run of the same sites
and epoch (the quiet reference used so far). For every row: MCEq baseline (SIBYLL23D, GSF 2026.1 with the
solar-cycle-24 average modulation, BK_USStd, theta 0) at the site's altitude with that cutoff. Only the cutoff changes
(docs/NOTES.md, "Fase 2c"). The solar modulation is held fixed although real storms often come with Forbush
decreases (not modelled). Writes runs/<run_id>/{storm.csv, summary.md, manifest.json}. I in m^-2 s^-1 sr^-1.
No interpretation (rule 6).
"""
from __future__ import annotations

import argparse
import csv
import statistics
import sys
import time
from pathlib import Path


def read_storm_cutoffs(path) -> list[dict]:
    """Vertical rows only (zenith 0): the flux is computed at theta = 0."""
    out = []
    with open(path) as f:
        for r in csv.DictReader(f):
            if float(r.get("zenith_deg") or 0.0) != 0.0:
                continue
            out.append(dict(site=r["point"].split("_kp")[0], epoch_year=float(r["epoch_year"]), kp=float(r["kp"]),
                            utc=r["utc"], tilt_deg=float(r["tilt_deg"]), R_C_GV=float(r["R_C_GV"])))
    return out


def add_kp0_ratio(rows) -> None:
    """I(>1)/I(>1) at Kp 0 at the same site, epoch and UTC (nan if that Kp 0 row is missing)."""
    base = {(r["site"], r["epoch_year"], r["utc"]): r["I_gt1"] for r in rows if r["kp"] == 0.0}
    for r in rows:
        b = base.get((r["site"], r["epoch_year"], r["utc"]))
        r["I_gt1_over_kp0_same_utc"] = r["I_gt1"] / b if b else float("nan")


def read_quiet_reference(path) -> dict:
    with open(path) as f:
        return {(r["point"], float(r["epoch_year"])): float(r["R_C_GV"]) for r in csv.DictReader(f)}


def main(argv=None):
    from cutoff.sites import load_site, resolve_sites_path
    from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
    from provenance import git_state, make_run_id, write_manifest
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cutoffs", required=True, help="cutoffs.csv of a cutoff_points.py --external T89 run")
    ap.add_argument("--quiet", required=True, help="cutoffs.csv of an internal-field-only run (same sites, epoch)")
    ap.add_argument("--topic", default="flux-storm")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    rows = read_storm_cutoffs(args.cutoffs)
    quiet = read_quiet_reference(args.quiet)
    calc = MuonFluxCalculator(FluxModel())
    cache = {}

    def I(site, R):
        key = (site, round(R, 6))
        if key not in cache:
            X = calc.depth_at_altitude_gcm2(load_site(site).alt_m)
            (s,) = calc.spectra(R, [X])
            cache[key] = (integral_flux(s, 1.0), integral_flux(s, 0.3))
        return cache[key]

    for r in rows:
        Rq = quiet[(r["site"], r["epoch_year"])]
        Iq1, Iq03 = I(r["site"], Rq)
        I1, I03 = I(r["site"], r["R_C_GV"])
        r.update(R_C_internal_only_GV=Rq, dR_C_vs_internal_only_GV=r["R_C_GV"] - Rq, I_gt1=I1,
                 I_gt1_over_internal_only=I1 / Iq1, I_gt0p3=I03, I_gt0p3_over_internal_only=I03 / Iq03)
    add_kp0_ratio(rows)
    with open(run_dir / "storm.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# Flux vs geomagnetic activity (T89c cutoffs), run {run_dir.name}",
             f"Cutoffs: {args.cutoffs}; quiet reference (internal field only): {args.quiet}. "
             "Fixed SC24-average modulation. I in m^-2 s^-1 sr^-1. No interpretation.", "",
             "| site | Kp | UTC | tilt deg | R_C GV | ΔR_C vs internal-only GV | I(>1) | I(>1)/I(internal-only) | "
             "I(>1)/I(Kp 0, same UTC) |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['site']} | {r['kp']:g} | {r['utc']} | {r['tilt_deg']:+.1f} | {r['R_C_GV']:.2f} | "
                     f"{r['dR_C_vs_internal_only_GV']:+.2f} | {r['I_gt1']:.3f} | {r['I_gt1_over_internal_only']:.4f} | "
                     f"{r['I_gt1_over_kp0_same_utc']:.4f} |")
    lines += ["", "UT means (over the UTC times of the run):", "",
              "| site | Kp | mean R_C GV | mean ΔR_C vs internal-only GV | mean I(>1)/I(internal-only) | "
              "min–max I(>1)/I(internal-only) | mean I(>1)/I(Kp 0) |",
              "|---|---|---|---|---|---|---|"]
    for site in dict.fromkeys(r["site"] for r in rows):
        for kp in sorted({r["kp"] for r in rows if r["site"] == site}):
            sel = [r for r in rows if r["site"] == site and r["kp"] == kp]
            q = [r["I_gt1_over_internal_only"] for r in sel]
            lines.append(f"| {site} | {kp:g} | {statistics.fmean(r['R_C_GV'] for r in sel):.3f} | "
                         f"{statistics.fmean(r['dR_C_vs_internal_only_GV'] for r in sel):+.3f} | "
                         f"{statistics.fmean(q):.4f} | {min(q):.4f}–{max(q):.4f} | "
                         f"{statistics.fmean(r['I_gt1_over_kp0_same_utc'] for r in sel):.4f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(),
                                note="only the cutoff changes; T89c cutoffs vs internal-field-only cutoff"),
                   outputs=["storm.csv", "summary.md"],
                   inputs=[Path(args.cutoffs), Path(args.quiet), resolve_sites_path()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
