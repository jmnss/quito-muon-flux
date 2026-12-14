"""Directional cutoffs and muon intensities at a site: field effect (IGRF vs traced dipole) vs method effect.

Definitions (docs/superpowers/specs/2026-12-04-directional-shielding-design.md):
- field effect   = R_C(IGRF, traced) / R_C(centred dipole, traced) − 1   (same code, same method);
- method effect  = R_C(centred dipole, traced) / R_Störmer(formula)  − 1 (same field, solid Earth + penumbra vs none);
- ΔR_NS(Z) = R_C(Z, Az 0) − R_C(Z, Az 180); ΔR_EW(Z) = R_C(Z, Az 90) − R_C(Z, Az 270);
- muon asymmetries A_NS = (I_S − I_N)/(I_S + I_N), A_EW = (I_W − I_E)/(I_W + I_E) (Az = arrival-from, clockwise from N).
Pure post-processing of existing runs; no new physics. Writes runs/<id>/{field_vs_method.csv, muon_asymmetry.csv,
summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path


def _key(z, a):
    return (float(z), float(a) % 360.0)


def read_cutoffs(path, expected=None):
    """``{(Z, Az): {R_U_GV, R_L_GV, R_C_GV}}`` from a cutoff_points.py cutoffs.csv (Az 360 → 0)."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[_key(r["zenith_deg"], r["azimuth_deg"])] = {k: float(r[k]) for k in ("R_U_GV", "R_L_GV", "R_C_GV")}
    if expected is not None and len(out) != expected:
        raise ValueError(f"{path}: {len(out)} directions, expected {expected} (incomplete run?)")
    return out


def read_table(path, value_cols):
    """``{(Z, Az): {col: float}}`` for the given columns of a CSV with zenith_deg/azimuth_deg."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[_key(r["zenith_deg"], r["azimuth_deg"])] = {c: float(r[c]) for c in value_cols}
    return out


def field_method_table(igrf, dipole, stormer):
    """One row per direction; raises ValueError if the IGRF and dipole runs do not have the same directions."""
    if set(igrf) != set(dipole):
        raise ValueError(f"direction sets differ: only IGRF {sorted(set(igrf) - set(dipole))}, "
                         f"only dipole {sorted(set(dipole) - set(igrf))}")
    rows = []
    for k in sorted(igrf):
        ig, di = igrf[k], dipole[k]
        st = stormer.get(k)
        rows.append({"zenith_deg": k[0], "azimuth_deg": k[1], "R_C_igrf_GV": ig["R_C_GV"],
                     "R_C_dipole_traced_GV": di["R_C_GV"], "R_Stormer_GV": "" if st is None else st,
                     "field_effect_rel": ig["R_C_GV"] / di["R_C_GV"] - 1.0,
                     "method_effect_rel": "" if st is None else di["R_C_GV"] / st - 1.0,
                     "penumbra_igrf_GV": ig["R_U_GV"] - ig["R_L_GV"],
                     "penumbra_dipole_GV": di["R_U_GV"] - di["R_L_GV"]})
    return rows


def format_vertical(row):
    """One summary line for the vertical row (Störmer may be missing)."""
    st = row["R_Stormer_GV"]
    st_txt = f"{st:.2f}" if st != "" else "n/a"
    return (f"Vertical: IGRF {row['R_C_igrf_GV']:.2f}, dipole traced {row['R_C_dipole_traced_GV']:.2f}, "
            f"Störmer {st_txt} GV.")


def axis_differences(values, z):
    """ΔR_NS and ΔR_EW at zenith z from ``{(Z, Az): R}``."""
    return {"NS": values[(z, 0.0)] - values[(z, 180.0)], "EW": values[(z, 90.0)] - values[(z, 270.0)]}


def max_abs_difference(ours, other):
    """max |R_C(ours) − R_other| over the directions of ``ours`` (all must be in ``other``) and where it occurs."""
    missing = set(ours) - set(other)
    if missing:
        raise ValueError(f"direction(s) missing in the other code: {sorted(missing)}")
    k = max(ours, key=lambda k: abs(ours[k]["R_C_GV"] - other[k]))
    return {"max_abs_GV": abs(ours[k]["R_C_GV"] - other[k]), "at": k}


def muon_asymmetry(flux_rows, column):
    """``{Z: {"NS": (I_S − I_N)/(I_S + I_N), "EW": (I_W − I_E)/(I_W + I_E)}}`` for Z with all four azimuths."""
    out = {}
    for z in sorted({k[0] for k in flux_rows}):
        try:
            n, e, s, w = (flux_rows[(z, a)][column] for a in (0.0, 90.0, 180.0, 270.0))
        except KeyError:
            continue
        out[z] = {"NS": (s - n) / (s + n), "EW": (w - e) / (w + e)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--igrf", default="runs/20261202-0909_cutoff-directions-usfq_181c951/cutoffs.csv")
    ap.add_argument("--dipole", required=True, help="cutoffs.csv of a cutoff_points.py --internal dipole run")
    ap.add_argument("--stormer", default="runs/20261203-2032_feasibility-ew_c438571/stormer_vs_igrf.csv")
    ap.add_argument("--flux-igrf", default="runs/20261202-1045_flux-directions_ed16d22/directions.csv")
    ap.add_argument("--flux-dipole", default=None, help="directions.csv of flux_directions.py on the dipole cutoffs")
    ap.add_argument("--otso-compare", default=None, help="compare.csv of otso_directional.py (code-to-code check)")
    ap.add_argument("--expected", type=int, default=33)
    ap.add_argument("--topic", default="compare-directional-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from provenance import git_state, make_run_id, write_manifest
    igrf = read_cutoffs(args.igrf, args.expected)
    dip = read_cutoffs(args.dipole, args.expected)
    st = {k: v["R_Stormer_GV"] for k, v in read_table(args.stormer, ["R_Stormer_GV"]).items()}
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)

    rows = field_method_table(igrf, dip, st)
    with open(run_dir / "field_vs_method.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    zs = sorted({k[0] for k in igrf if k[0] > 0})
    L = [f"# Field vs method effect on directional cutoffs ({args.topic})", "",
         f"Run `{run_dir.name}`. field = IGRF traced / dipole traced − 1; method = dipole traced / Störmer formula − 1."
         " ΔR in GV. Post-processing, no verdict.", "",
         "| Z | ΔR_NS IGRF | ΔR_NS dipole traced | ΔR_NS Störmer | ΔR_EW IGRF | ΔR_EW dipole traced | ΔR_EW Störmer |"
         " field effect min / max | method effect min / max |", "|---|---|---|---|---|---|---|---|---|"]
    for z in zs:
        a = axis_differences({k: v["R_C_GV"] for k, v in igrf.items()}, z)
        b = axis_differences({k: v["R_C_GV"] for k, v in dip.items()}, z)
        c = axis_differences(st, z)
        fe = [r["field_effect_rel"] for r in rows if r["zenith_deg"] == z]
        me = [r["method_effect_rel"] for r in rows if r["zenith_deg"] == z and r["method_effect_rel"] != ""]
        L.append(f"| {z:g} | {a['NS']:+.2f} | {b['NS']:+.2f} | {c['NS']:+.2f} | {a['EW']:+.2f} | {b['EW']:+.2f} |"
                 f" {c['EW']:+.2f} | {100*min(fe):+.1f} % / {100*max(fe):+.1f} % |"
                 f" {100*min(me):+.1f} % / {100*max(me):+.1f} % |")
    L += ["", format_vertical(rows[0])]
    wide = [r for r in rows if max(r["penumbra_igrf_GV"], r["penumbra_dipole_GV"]) > 0.5]
    if wide:
        L += ["", "Directions with penumbra width > 0.5 GV (R_C compared anyway): " +
              ", ".join(f"({r['zenith_deg']:g}, {r['azimuth_deg']:g}): IGRF {r['penumbra_igrf_GV']:.2f}, "
                        f"dipole {r['penumbra_dipole_GV']:.2f}" for r in wide)]
    if args.otso_compare:
        oc = read_table(args.otso_compare, ["R_C_igrf_ours_dR0.01_GV", "R_C_dipole_ours_dR0.01_GV"])
        di_ = max_abs_difference(dip, {k: v["R_C_dipole_ours_dR0.01_GV"] for k, v in oc.items()})
        ig_ = max_abs_difference(igrf, {k: v["R_C_igrf_ours_dR0.01_GV"] for k, v in oc.items()})
        L += ["", "## Code to code (ours vs OTSO; OTSO at dR 0.01 GV; ours at the dR of the input runs, see their manifests)", "",
              f"- dipole: max |Δ| = {di_['max_abs_GV']:.3f} GV at {di_['at']}",
              f"- IGRF: max |Δ| = {ig_['max_abs_GV']:.3f} GV at {ig_['at']}"]
    outputs = ["field_vs_method.csv", "summary.md"]
    inputs = [Path(args.igrf), Path(args.dipole), Path(args.stormer)] + (
        [Path(args.otso_compare)] if args.otso_compare else [])
    if args.flux_dipole:
        cols = ["I_gt1", "I_gt0p3"]
        fi = read_table(args.flux_igrf, cols)
        fd = read_table(args.flux_dipole, cols)
        if set(fi) != set(fd):
            raise ValueError("flux direction sets differ between the IGRF and dipole runs")
        arows = []
        for col in cols:
            ai, ad = muon_asymmetry(fi, col), muon_asymmetry(fd, col)
            for z in sorted(ai):
                arows.append({"column": col, "zenith_deg": z, "A_NS_igrf": ai[z]["NS"], "A_NS_dipole": ad[z]["NS"],
                              "A_NS_field": ai[z]["NS"] - ad[z]["NS"], "A_EW_igrf": ai[z]["EW"],
                              "A_EW_dipole": ad[z]["EW"], "A_EW_field": ai[z]["EW"] - ad[z]["EW"]})
        with open(run_dir / "muon_asymmetry.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(arows[0]))
            w.writeheader()
            w.writerows(arows)
        L += ["", "## Muon asymmetries (MCEq, cutoff of each direction; no muon bending in the atmosphere)", "",
              "A_NS = (I_S − I_N)/(I_S + I_N), A_EW = (I_W − I_E)/(I_W + I_E); field = IGRF − dipole traced.", "",
              "| I | Z | A_NS IGRF | A_NS dipole | A_NS field | A_EW IGRF | A_EW dipole | A_EW field |",
              "|---|---|---|---|---|---|---|---|"]
        for r in arows:
            L.append(f"| {r['column']} | {r['zenith_deg']:g} | {100*r['A_NS_igrf']:+.2f} % | {100*r['A_NS_dipole']:+.2f} %"
                     f" | {100*r['A_NS_field']:+.2f} % | {100*r['A_EW_igrf']:+.2f} % | {100*r['A_EW_dipole']:+.2f} %"
                     f" | {100*r['A_EW_field']:+.2f} % |")
        outputs.append("muon_asymmetry.csv")
        inputs += [Path(args.flux_igrf), Path(args.flux_dipole)]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"definitions": "see module docstring", "site": "usfq_cumbaya", "epoch": 2027.0},
                   outputs=outputs, inputs=inputs, wall_time_s=time.perf_counter() - t0,
                   notes="Post-processing of existing runs.", start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
