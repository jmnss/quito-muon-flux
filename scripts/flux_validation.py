"""Phase 3 validation: MCEq vertical muon spectra vs BESS Norikura and Tsukuba (gate in config/gate_phase3_bess.yaml).

Writes runs/<run_id>/{validation.csv, spectra.csv, summary.md, gate.json, manifest.json}. The gate uses only the
baseline model; the variants are sensitivities (reported, never used to pick a model).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml

from flux.convert import bin_average_loglog
from flux.mceq_flux import FluxModel, MuonFluxCalculator
from flux.refdata import load_bess
from provenance import git_state, make_run_id, write_manifest

MONTH = {9: "September", 12: "December"}


def variants(gate):
    """(name, matrix-settings key, FluxModel kwargs without time_interval, primary override, cutoff on?)"""
    base = dict(interaction_model="SIBYLL23D", density=("CORSIKA", ("BK_USStd", None)))
    out = [("baseline", base, "GSF2026.1", "month", True),
           ("no_cutoff", base, "GSF2026.1", "month", False),
           ("H3a", base, "H3a", None, True),
           ("GSF_SC24avg", base, "GSF2026.1", "SC24", True)]
    for im in ("DPMJETIII193", "EPOSLHC", "QGSJETII04", "SIBYLL23E"):
        out.append((f"int_{im}", dict(base, interaction_model=im), "GSF2026.1", "month", True))
    out.append(("atm_USStd", dict(base, density=("CORSIKA", ("USStd", None))), "GSF2026.1", "month", True))
    out.append(("atm_MSIS00", dict(base, density="MSIS00"), "GSF2026.1", "month", True))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gate", default="config/gate_phase3_bess.yaml")
    ap.add_argument("--only-baseline", action="store_true")
    ap.add_argument("--topic", default="flux-validation-bess")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    gate = yaml.safe_load(Path(args.gate).read_text())
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    refs = {}
    for site, r in gate["references"].items():
        digest = hashlib.sha256(Path(r["file"]).read_bytes()).hexdigest()
        if digest != r["sha256"]:
            raise SystemExit(f"checksum mismatch for {r['file']}")
        refs[site] = load_bess(r["file"])

    vlist = variants(gate)[:1] if args.only_baseline else variants(gate)
    rows, spec_rows, calcs = [], [], {}
    for name, mat, primary, modulation, cut_on in vlist:
        for site, r in gate["references"].items():
            ti = tuple(r["time_interval"]) if modulation == "month" else None
            dens = mat["density"]
            if dens == "MSIS00":  # NRLMSISE-00 at the MCEq "Tsukuba" location, month of the measurement
                dens = ("MSIS00", ("Tsukuba", MONTH[r["time_interval"][0] % 100]))
            key = (mat["interaction_model"], str(dens))
            if key not in calcs:
                ts = time.perf_counter()
                calcs[key] = MuonFluxCalculator(FluxModel(interaction_model=mat["interaction_model"], density=dens))
                print(f"init {key} {time.perf_counter() - ts:.0f} s surface X {calcs[key].surface_depth_gcm2:.1f}",
                      file=sys.stderr)
            calc = calcs[key]
            base_key = ("SIBYLL23D", str(("CORSIKA", ("BK_USStd", None))))
            for old in [k for k in calcs if k not in (key, base_key)]:
                del calcs[old]      # keep memory below ~4 GB (review 2026-12-02): drop finished variants
            calc.set_primary_options(primary, ti)
            (sp,) = calc.spectra(r["cutoff_GV"] if cut_on else None, [r["depth_gcm2"]])
            t = refs[site]
            for i in range(len(t["p_lo"])):
                lo, hi = t["p_lo"][i], t["p_hi"][i]
                m_p = bin_average_loglog(sp.p_GeVc, sp.mup, lo, hi)
                m_m = bin_average_loglog(sp.p_GeVc, sp.mum, lo, hi)
                rows.append(dict(variant=name, site=site, p_lo=lo, p_hi=hi, bess_tot=t["flux_tot"][i],
                                 bess_err=t["err_tot"][i], mceq_tot=m_p + m_m, ratio=(m_p + m_m) / t["flux_tot"][i],
                                 mceq_mup=m_p, mceq_mum=m_m, bess_charge_ratio=t["flux_mup"][i] / t["flux_mum"][i],
                                 mceq_charge_ratio=m_p / m_m,
                                 gated=bool(lo >= gate["momentum_min_GeVc"])))
            sel = (sp.p_GeVc > 0.3) & (sp.p_GeVc < 2e3)
            for p, a, b in zip(sp.p_GeVc[sel], sp.mup[sel], sp.mum[sel]):
                spec_rows.append(dict(variant=name, site=site, depth_gcm2=sp.depth_gcm2, p_GeVc=p, mup=a, mum=b))
            print(f"{name} {site} done", file=sys.stderr)

    with open(run_dir / "validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    with open(run_dir / "spectra.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(spec_rows[0]))
        w.writeheader(); w.writerows(spec_rows)

    tol = gate["tolerance_rel"]
    lines = ["| variant | site | gated bins | max abs(ratio-1) | rms(ratio-1) | ratio range | within tol |", "|---|---|---|---|---|---|---|"]
    gate_res = {}
    for name, *_ in vlist:
        for site in gate["references"]:
            g = [r for r in rows if r["variant"] == name and r["site"] == site and r["gated"]]
            d = np.array([r["ratio"] - 1 for r in g])
            n_ok = int(np.sum(np.abs(d) <= tol))
            lines.append(f"| {name} | {site} | {len(g)} | {np.max(np.abs(d)):.3f} | {np.sqrt(np.mean(d**2)):.3f} | "
                         f"{1 + d.min():.3f}–{1 + d.max():.3f} | {n_ok}/{len(g)} |")
            if name == "baseline":
                gate_res[site] = dict(n_bins=len(g), n_within=n_ok, max_abs_dev=float(np.max(np.abs(d))))
    passed = all(v["n_within"] == v["n_bins"] for v in gate_res.values())
    (run_dir / "gate.json").write_text(json.dumps(dict(gate=args.gate, tolerance_rel=tol, sites=gate_res,
                                                       passed=passed), indent=2))
    (run_dir / "summary.md").write_text(
        f"# MCEq vs BESS (vertical mu+ + mu-), run {run_dir.name}\nGate ({args.gate}): tolerance {tol}, bins p_lo >= "
        f"{gate['momentum_min_GeVc']} GeV/c, baseline only. **Gate passed: {passed}**\n\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"GATE passed={passed} {gate_res}")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(gate=gate, variants=[dict(name=v[0], matrices=str(v[1]), primary=v[2],
                                                          modulation=v[3], cutoff=v[4]) for v in vlist],
                                flux="vertical (theta 0) mu+ + mu-, dN/dp converted from MCEq dN/dEk (p/E)",
                                bin_average="log-log interpolation on the MCEq grid"),
                   outputs=["validation.csv", "spectra.csv", "summary.md", "gate.json"],
                   inputs=[Path(args.gate)] + [Path(r["file"]) for r in gate["references"].values()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
