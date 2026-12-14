"""Evaluate the two phase 2c gates (docs/NOTES.md, "Fase 2c"); tolerances are read from the gate configs.

  python scripts/gate_2c.py otso --ours runs/<t89 run>/cutoffs.csv --otso runs/<otso run>/otso_cutoffs.csv
  python scripts/gate_2c.py published --ours runs/<gate run>/cutoffs.csv

otso: per (point, epoch) |R_C(ours) − R_C(OTSO)| ≤ tolerance (config/gate_2c_otso_t89.yaml); every declared
(Kp, UTC) case must be present in both files.
published: per (lat, lon, Kp) the mean of our R_C over the UTC times vs refs_pending/smartshea1999_t89_450km_andes.csv
(sha256 checked against config/gate_2c_smartshea1999.yaml). Prints a table and PASS/FAIL; exit code 0 = pass.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import statistics
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def _rows(path):
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith("#")))


def gate_otso(ours_path, otso_path, cfg, n_expected):
    """Per (point, epoch). Missing points on either side count as failures; the union must have n_expected keys."""
    ours = {(r["point"], float(r["epoch_year"])): float(r["R_C_GV"]) for r in _rows(ours_path)}
    otso = {(r["point"], float(r["epoch_year"])): float(r["R_C_GV"]) for r in _rows(otso_path)}
    tol = float(cfg["tolerance_GV"])
    keys = sorted(set(ours) | set(otso))
    out = []
    for k in keys:
        a, b = ours.get(k, float("nan")), otso.get(k, float("nan"))
        d = a - b
        out.append((k, a, b, d, bool(abs(d) <= tol)))
    while len(out) < n_expected:                      # declared points that neither file has
        out.append((("<missing>", float("nan")), float("nan"), float("nan"), float("nan"), False))
    return out, tol


def gate_published(ours_path, cfg, ref_path):
    """Mean of our R_C over the declared UTC times per (lat, lon, Kp); a group without exactly those UTC times fails.
    Rows must be vertical, T89c and of the gate's epoch (ValueError otherwise)."""
    tol = float(cfg["tolerance_GV"])
    utc_req = {u if len(u) > 16 else u + ":00" for u in cfg["configuration"]["utc"]}
    ref = {(float(r["lat_deg"]), float(r["lon_E_deg"]) % 360, float(r["kp"])): float(r["R_C_GV"])
           for r in _rows(ref_path)}
    acc = {}
    for r in _rows(ours_path):
        if r["external"] != "T89c" or float(r["zenith_deg"]) != 0.0 or float(r["epoch_year"]) != float(cfg["epoch"]):
            raise ValueError(f"row {r['point']}: external={r['external']} zenith={r['zenith_deg']} "
                             f"epoch={r['epoch_year']} does not match the gate configuration")
        key = (float(r["lat_deg"]), float(r["lon_deg"]) % 360, float(r["kp"]))
        acc.setdefault(key, {})[r["utc"][:19]] = float(r["R_C_GV"])
    out = []
    for k in sorted(ref):
        got = acc.get(k, {})
        vals = list(got.values())
        m = statistics.fmean(vals) if vals else float("nan")
        complete = set(got) == utc_req
        out.append((k, m, len(vals), ref[k], m - ref[k], bool(complete and abs(m - ref[k]) <= tol)))
    return out, tol


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["otso", "published"])
    ap.add_argument("--ours", required=True)
    ap.add_argument("--otso")
    args = ap.parse_args(argv)
    if args.which == "otso":
        cfg = yaml.safe_load(open(ROOT / "config" / "gate_2c_otso_t89.yaml"))
        res, tol = gate_otso(args.ours, args.otso, cfg, n_expected=len(cfg["kp"]) * len(cfg["utc"]))
        print("| point | ours R_C GV | OTSO R_C GV | Δ GV | ok |\n|---|---|---|---|---|")
        for k, a, b, d, ok in res:
            print(f"| {k[0]} | {a:.2f} | {b:.2f} | {d:+.2f} | {'yes' if ok else 'NO'} |")
        n_ok = sum(r[-1] for r in res)
    else:
        cfg = yaml.safe_load(open(ROOT / "config" / "gate_2c_smartshea1999.yaml"))
        ref_path = ROOT / cfg["reference"]
        h = hashlib.sha256(ref_path.read_bytes()).hexdigest()
        if h != cfg["reference_sha256"]:
            raise SystemExit(f"reference sha256 {h} != config {cfg['reference_sha256']}")
        res, tol = gate_published(args.ours, cfg, ref_path)
        print("| lat | lon E | Kp | ours mean R_C GV (n UT) | SmartShea1999 GV | Δ GV | ok |\n|---|---|---|---|---|---|---|")
        for (la, lo, kp), m, n, ref, d, ok in res:
            print(f"| {la:g} | {lo:g} | {kp:g} | {m:.3f} ({n}) | {ref:.2f} | {d:+.3f} | {'yes' if ok else 'NO'} |")
        n_ok = sum(r[-1] for r in res)
    verdict = "PASS" if n_ok == len(res) else "FAIL"
    print(f"\n{n_ok}/{len(res)} within {tol} GV -> {verdict}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
