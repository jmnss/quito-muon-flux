"""Phase 2b alternative gate (config/gate_2b_table1a.yaml, fixed 2026-12-02) applied to one or more cutoff_points.py
runs, plus the coherence rule of the 5 GV rerun (LOG.md 2026-12-08: R_U equal to the previous run and R_C new <= old,
both within 1e-9 GV). Points are matched by (lat, lon). Writes runs/<id>/{gate.csv, summary.md, manifest.json}.
Usage: --new RUN [RUN ...] --old RUN [RUN ...] [--config config/gate_2b_table1a.yaml]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import sys
import time
from pathlib import Path

import yaml

EPS_GV = 1e-9


def _rows(run_dirs, epoch=None):
    """Rows of the runs keyed by (lat, lon). Refuses duplicate points, another epoch than the gate's, and non-vertical rows
    (the reference is the vertical cutoff)."""
    out = {}
    for d in run_dirs:
        for r in csv.DictReader(open(Path(d) / "cutoffs.csv")):
            k = (round(float(r["lat_deg"]), 6), round(float(r["lon_deg"]), 6))
            if k in out:
                raise ValueError(f"duplicate point {k} in {d}")
            if epoch is not None and abs(float(r["epoch_year"]) - float(epoch)) > 1e-9:
                raise ValueError(f"epoch {r['epoch_year']} of {k} in {d} is not the gate epoch {epoch}")
            if r.get("zenith_deg") not in (None, "") and abs(float(r["zenith_deg"])) > 1e-9:
                raise ValueError(f"zenith {r['zenith_deg']} of {k} in {d}: the gate is for the vertical cutoff")
            out[k] = r
    return out


def evaluate(config, new_runs, old_runs):
    cfg = yaml.safe_load(Path(config).read_text())
    ref_path = Path(cfg["reference"])
    if hashlib.sha256(ref_path.read_bytes()).hexdigest() != cfg["reference_sha256"]:
        raise ValueError(f"sha256 of {ref_path} does not match the gate config")
    ref = {(round(float(r["lat_deg"]), 6), round(float(r["lon_E_deg"]), 6)): float(r[cfg["quantity"]])
           for r in csv.DictReader(line for line in open(ref_path) if not line.startswith("#"))}
    if cfg["pass_rule"] != "all":
        raise ValueError(f"pass_rule {cfg['pass_rule']!r} is not implemented (only 'all')")
    new, old = _rows(new_runs, cfg.get("epoch")), _rows(old_runs, cfg.get("epoch"))
    rows = []
    for k, rv in sorted(ref.items()):
        n, o = new.get(k), old.get(k)
        rc = float(n["R_C_GV"]) if n else float("nan")
        row = {"lat_deg": k[0], "lon_E_deg": k[1], "R_ref_GV": rv, "R_C_new_GV": rc, "delta_GV": rc - rv,
               "within_tol": bool(n) and abs(rc - rv) <= cfg["tolerance_GV"] + EPS_GV,
               "R_C_old_GV": float(o["R_C_GV"]) if o else float("nan"),
               "R_U_equal": bool(n and o) and abs(float(n["R_U_GV"]) - float(o["R_U_GV"])) <= EPS_GV,
               "R_C_new_le_old": bool(n and o) and float(n["R_C_GV"]) <= float(o["R_C_GV"]) + EPS_GV}
        rows.append(row)
    found = [r for r in rows if r["R_C_new_GV"] == r["R_C_new_GV"]]
    return {"rows": rows, "n": len(found), "n_ref": len(ref),
            "unpaired": [(r["lat_deg"], r["lon_E_deg"]) for r in rows
                         if r["R_C_new_GV"] != r["R_C_new_GV"] or r["R_C_old_GV"] != r["R_C_old_GV"]],
            "gate_pass": all(r["within_tol"] for r in rows),
            "coherent": all(r["R_U_equal"] and r["R_C_new_le_old"] for r in rows),
            "max_abs_delta_GV": max((abs(r["delta_GV"]) for r in found), default=float("nan")),
            "tolerance_GV": cfg["tolerance_GV"]}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", default="config/gate_2b_table1a.yaml")
    ap.add_argument("--new", nargs="+", required=True)
    ap.add_argument("--old", nargs="+", required=True)
    ap.add_argument("--topic", default="gate-2b-table1a-stop5")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from provenance import git_state, make_run_id, write_manifest
    res = evaluate(args.config, args.new, args.old)
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    with open(run_dir / "gate.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res["rows"][0]))
        w.writeheader()
        w.writerows(res["rows"])
    changed = [r for r in res["rows"] if abs(r["R_C_new_GV"] - r["R_C_old_GV"]) > EPS_GV]
    L = [f"# Phase 2b alternative gate with the 5 GV stop ({args.topic})", "",
         f"Run `{run_dir.name}`. Points found {res['n']}/{res['n_ref']}. Gate (|ΔR_C| ≤ {res['tolerance_GV']} GV, all): "
         f"**{'PASS' if res['gate_pass'] else 'FAIL'}**; max |ΔR_C| = {res['max_abs_delta_GV']:.3f} GV. Coherence with "
         f"the previous runs (R_U equal, R_C new ≤ old): **{'yes' if res['coherent'] else 'NO'}**. "
         f"Points whose R_C changed: {len(changed)}. Points without a pair (new or old missing): "
         f"{len(res['unpaired'])}{': ' + ', '.join(f'({a:g}, {b:g})' for a, b in res['unpaired']) if res['unpaired'] else ''}.",
         ""]
    L += ["| lat | lon E | ref | new | Δ | old |", "|---|---|---|---|---|---|"]
    L += [f"| {r['lat_deg']:g} | {r['lon_E_deg']:g} | {r['R_ref_GV']:.2f} | {r['R_C_new_GV']:.2f} | {r['delta_GV']:+.2f} |"
          f" {r['R_C_old_GV']:.2f} |" for r in res["rows"]
          if not r["within_tol"] or r in changed or abs(r["delta_GV"]) > 0.05]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics={"gate": args.config, "coherence_eps_GV": EPS_GV},
                   outputs=["gate.csv", "summary.md"],
                   inputs=[Path(args.config)] + [Path(d) / "cutoffs.csv" for d in args.new + args.old],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state, notes="LOG.md 2026-12-08 criteria.")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
