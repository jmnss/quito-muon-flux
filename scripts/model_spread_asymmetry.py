"""T6 (NOTES.md 2026-12-05, delegated): spread of the muon N–S asymmetry A_NS over MCEq model combinations.

Each model combination contributes one flux_directions.py run with IGRF-14 cutoffs and one with traced-dipole cutoffs
(same model). For each zenith and threshold (I_gt1, I_gt0p3): A_NS(IGRF), A_NS(dipole) and their difference per model,
then min and max over models. The band is min–max over models, NOT a confidence interval. Each input run's manifest
must name the interaction/primary pair given on the command line (checked). Post-processing; no verdict.
Usage: --pair LABEL IGRF_RUN_DIR DIPOLE_RUN_DIR (repeat). Writes runs/<id>/{asymmetry_by_model.csv, summary.md,
manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
import time
from pathlib import Path

_spec = importlib.util.spec_from_file_location("compare_directional", Path(__file__).with_name("compare_directional.py"))
_cd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_cd)

COLS = ("I_gt1", "I_gt0p3")


def run_model(run_dir: Path) -> tuple[str, str]:
    """(interaction, primary) actually used by a flux_directions.py run, from its manifest."""
    m = json.loads((Path(run_dir) / "manifest.json").read_text())
    phys = m["physics"]
    model = phys.get("model", phys["baseline"])  # runs before the --interaction option: model = baseline
    return model["interaction_model"], model["primary"]


def asymmetry_rows(label, flux_igrf, flux_dip):
    """Rows {model, column, zenith_deg, A_NS_igrf, A_NS_dipole, A_NS_field} for one model."""
    if set(flux_igrf) != set(flux_dip):
        raise ValueError(f"{label}: direction sets differ between the IGRF and dipole runs")
    rows = []
    for col in COLS:
        ai, ad = _cd.muon_asymmetry(flux_igrf, col), _cd.muon_asymmetry(flux_dip, col)
        for z in sorted(ai):
            if z == 0:
                continue
            rows.append({"model": label, "column": col, "zenith_deg": z, "A_NS_igrf": ai[z]["NS"],
                         "A_NS_dipole": ad[z]["NS"], "A_NS_field": ai[z]["NS"] - ad[z]["NS"]})
    return rows


def spread(rows):
    """{(column, Z): {quantity: (min, max, label_min, label_max)}} over models."""
    out = {}
    for key in sorted({(r["column"], r["zenith_deg"]) for r in rows}):
        sel = [r for r in rows if (r["column"], r["zenith_deg"]) == key]
        out[key] = {}
        for q in ("A_NS_igrf", "A_NS_dipole", "A_NS_field"):
            lo = min(sel, key=lambda r: r[q])
            hi = max(sel, key=lambda r: r[q])
            out[key][q] = (lo[q], hi[q], lo["model"], hi["model"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pair", nargs=3, action="append", required=True, metavar=("LABEL", "IGRF_RUN", "DIPOLE_RUN"))
    ap.add_argument("--topic", default="model-spread-asym-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from provenance import git_state, make_run_id, write_manifest
    rows, inputs, models = [], [], {}
    for label, ri, rd in args.pair:
        mi, md = run_model(ri), run_model(rd)
        if mi != md:
            raise ValueError(f"{label}: IGRF run uses {mi}, dipole run uses {md}")
        if label != f"{mi[0]}+{mi[1]}":
            raise ValueError(f"label {label!r} does not match the manifests ({mi[0]}+{mi[1]})")
        models[label] = {"igrf_run": ri, "dipole_run": rd}
        fi = _cd.read_table(Path(ri) / "directions.csv", list(COLS))
        fd = _cd.read_table(Path(rd) / "directions.csv", list(COLS))
        rows += asymmetry_rows(label, fi, fd)
        inputs += [Path(ri) / "directions.csv", Path(rd) / "directions.csv"]
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    with open(run_dir / "asymmetry_by_model.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    sp = spread(rows)
    L = [f"# A_NS spread over MCEq models ({args.topic})", "",
         f"Run `{run_dir.name}`. A_NS = (I_S − I_N)/(I_S + I_N), point directions (no telescope acceptance), no muon"
         " bending in the atmosphere. Band = min–max over models, not a confidence interval. No verdict.", "",
         "Models: " + ", ".join(models), "",
         "| I | Z | A_NS IGRF min–max | A_NS dipole min–max | IGRF − dipole min–max |", "|---|---|---|---|---|"]
    for (col, z), d in sp.items():
        L.append(f"| {col} | {z:g} | " + " | ".join(f"{100*d[q][0]:.2f}–{100*d[q][1]:.2f} %"
                                                     for q in ("A_NS_igrf", "A_NS_dipole", "A_NS_field")) + " |")
    L += ["", "## Per model", "", "| model | I | Z | A_NS IGRF | A_NS dipole | IGRF − dipole |", "|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['model']} | {r['column']} | {r['zenith_deg']:g} | {100*r['A_NS_igrf']:.2f} % |"
                 f" {100*r['A_NS_dipole']:.2f} % | {100*r['A_NS_field']:.2f} % |")
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config={"models": models, "topic": args.topic},
                   physics={"definitions": "see module docstring", "site": "usfq_cumbaya", "epoch": 2027.0},
                   outputs=["asymmetry_by_model.csv", "summary.md"], inputs=inputs,
                   wall_time_s=time.perf_counter() - t0, start_state=start_state,
                   notes="T6 of the abstract review; decision in docs/NOTES.md 2026-12-05 (delegated).")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
