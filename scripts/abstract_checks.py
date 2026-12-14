"""Post-processing checks for the eSPACE 2027 abstract review (2026-12-05, tasks T3 and T4).

- T3: field effect R_C(IGRF) / R_C(centred dipole) − 1 on the fine OTSO sky map (both fields from OUR coefficients,
  same code, same method; run 20261204-0212_otso-skymap-fine-usfq_a09ed8b): max (raise) and min (lowering) per
  zenith, with the azimuth where they occur.
- T4: code-to-code statistics, ours vs OTSO (same coefficients), over every direction both codes computed:
  max |Δ|, RMS Δ, mean Δ, and the direction of the max, for IGRF and for the centred dipole.
Pure post-processing of existing runs; no new physics, no verdict. Writes runs/<id>/{field_effect_fine.csv,
code_to_code.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

FINE = "runs/20261204-0212_otso-skymap-fine-usfq_a09ed8b"


def _key(z, a):
    return (float(z), float(a) % 360.0)


def read_otso_skymap(path):
    """``{(Z, Az): R_C_GV}`` from an OTSO sky-map CSV (columns Zenith, Azimuth, 'Rc [GV]'); Az 360 → 0."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[_key(r["Zenith"], r["Azimuth"])] = float(r["Rc [GV]"])
    return out


def field_effect_extremes(igrf, dipole):
    """Per zenith Z > 0: ``{Z: {max_rel, az_max, min_rel, az_min}}`` of igrf/dipole − 1 (same direction keys)."""
    if set(igrf) != set(dipole):
        raise ValueError("direction sets differ between the IGRF and dipole sky maps")
    out = {}
    for z in sorted({k[0] for k in igrf if k[0] > 0}):
        rel = {k[1]: igrf[k] / dipole[k] - 1.0 for k in igrf if k[0] == z}
        az_max = max(rel, key=rel.get)
        az_min = min(rel, key=rel.get)
        out[z] = {"max_rel": rel[az_max], "az_max": az_max, "min_rel": rel[az_min], "az_min": az_min,
                  "n_azimuths": len(rel)}
    return out


def difference_stats(a, b):
    """Statistics of a − b over the common keys: n, max_abs, at (key of max_abs), rms, mean."""
    keys = sorted(set(a) & set(b))
    if not keys:
        raise ValueError("no common directions")
    d = {k: a[k] - b[k] for k in keys}
    at = max(d, key=lambda k: abs(d[k]))
    return {"n": len(keys), "max_abs": abs(d[at]), "at": at, "rms": math.sqrt(sum(v * v for v in d.values()) / len(d)),
            "mean": sum(d.values()) / len(d)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fine-run", default=FINE)
    ap.add_argument("--topic", default="abstract-checks-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from provenance import git_state, make_run_id, write_manifest
    fine = Path(args.fine_run)
    f_ig = fine / "otso_skymap_igrf_ours_dR0.01.csv"
    f_di = fine / "otso_skymap_dipole_ours_dR0.01.csv"
    f_cmp = fine / "compare.csv"
    ig, di = read_otso_skymap(f_ig), read_otso_skymap(f_di)
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)

    fe = field_effect_extremes(ig, di)
    with open(run_dir / "field_effect_fine.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["zenith_deg", "azimuth_deg", "R_C_igrf_ours_GV", "R_C_dipole_ours_GV", "field_effect_rel"])
        for k in sorted(ig):
            w.writerow([k[0], k[1], ig[k], di[k], ig[k] / di[k] - 1.0])

    ours, otso_ig, otso_di = {}, {}, {}
    with open(f_cmp) as fh:
        for r in csv.DictReader(fh):
            k = _key(r["zenith_deg"], r["azimuth_deg"])
            ours[k] = float(r["R_C_ours_IGRF_GV"])
            otso_ig[k] = float(r["R_C_igrf_ours_dR0.01_GV"])
            otso_di[k] = float(r["R_C_dipole_ours_dR0.01_GV"])
    s_ig = difference_stats(ours, otso_ig)
    # Our traced dipole at the same 33 directions (run used by compare_directional.py).
    f_dip_ours = Path("runs/20261204-0211_cutoff-directions-dipole-usfq_20d1776/cutoffs.csv")
    dip_ours = {}
    with open(f_dip_ours) as fh:
        for r in csv.DictReader(fh):
            dip_ours[_key(r["zenith_deg"], r["azimuth_deg"])] = float(r["R_C_GV"])
    s_di = difference_stats(dip_ours, otso_di)
    with open(run_dir / "code_to_code.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "n_directions", "max_abs_GV", "at_zenith_deg", "at_azimuth_deg", "rms_GV", "mean_GV"])
        for name, s in (("igrf", s_ig), ("dipole", s_di)):
            w.writerow([name, s["n"], s["max_abs"], s["at"][0], s["at"][1], s["rms"], s["mean"]])

    L = [f"# Abstract checks ({args.topic})", "",
         f"Run `{run_dir.name}`. Post-processing of `{fine.name}` (OTSO, dR 0.01 GV, our IGRF-14 and centred-dipole"
         " coefficients, epoch 2027.0). No verdict.", "",
         "## T3: field effect = R_C(IGRF) / R_C(dipole) − 1, OTSO fine grid (15° azimuth)", "",
         "| Z | n Az | max (raise) | at Az | min (lowering) | at Az |", "|---|---|---|---|---|---|"]
    for z, e in fe.items():
        L.append(f"| {z:g} | {e['n_azimuths']} | {100*e['max_rel']:+.1f} % | {e['az_max']:g} | "
                 f"{100*e['min_rel']:+.1f} % | {e['az_min']:g} |")
    L += ["", "## T4: ours − OTSO (same coefficients), over the directions both codes computed", "",
          "| field | n | max |Δ| (GV) | at (Z, Az) | RMS (GV) | mean (GV) |", "|---|---|---|---|---|---|"]
    for name, s in (("IGRF-14", s_ig), ("centred dipole", s_di)):
        L.append(f"| {name} | {s['n']} | {s['max_abs']:.3f} | ({s['at'][0]:g}, {s['at'][1]:g}) | {s['rms']:.3f} |"
                 f" {s['mean']:+.3f} |")
    L += ["", "Our tracer at dR 0.05 GV (input-run manifests); OTSO at dR 0.01 GV."]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics={"definitions": "see module docstring", "site": "usfq_cumbaya", "epoch": 2027.0},
                   outputs=["field_effect_fine.csv", "code_to_code.csv", "summary.md"],
                   inputs=[f_ig, f_di, f_cmp, f_dip_ours], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state, notes="Post-processing for the abstract review (T3, T4).")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
