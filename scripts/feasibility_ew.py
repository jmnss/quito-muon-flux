"""Feasibility of an east–west muon asymmetry measurement at a site, from existing runs (no new physics).

What it computes (docs/NOTES.md, "Viabilidad este–oeste (2026-12-03)"):
1. Rate of a two-paddle coincidence telescope (two coaxial parallel squares of side a, plane separation d),
   tilted to zenith Z towards geographic azimuth Az, by Monte Carlo over the telescope acceptance, with the
   muon intensity map I(Z, Az) of a ``flux_directions.py`` run (MCEq, cutoff of each direction, no muon
   bending in the atmosphere, no detector threshold besides the integral lower limit, efficiency eps).
2. The east–west asymmetry A = (W - E)/(W + E) seen by such telescopes (smeared over their acceptance),
   the counts needed for a target sigma_A and the live time per orientation.
3. Störmer (centred dipole of IGRF-14 at the epoch) directional cutoffs at the same (Z, Az) as the IGRF-14
   tracer run, and the site's dipole and dip latitudes.
4. Purely statistical sensitivities: barometric coefficient from a month of hourly bins, and a Forbush
   decrease in daily means, as functions of the counting rate (parametric; no data are read).

No CosmicWatch data are read. Rates are model rates and must be replaced by measured ones.
Writes runs/<run_id>/{telescope.csv, stormer_vs_igrf.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

M2_PER_CM2 = 1e-4  # unit conversion cm^2 -> m^2 (exact)
SECONDS_PER_HOUR = 3600.0  # exact
SECONDS_PER_DAY = 86400.0  # exact


# ----------------------------------------------------------------------------------------------- intensity map
@dataclass
class IntensityMap:
    """I(Z, Az) on a grid; linear interpolation of log I in zenith and (periodically) in azimuth.

    Z in degrees (ascending, first row may be the vertical), Az in degrees (equally spaced, from 0).
    Beyond the last zenith row, log I is extrapolated linearly from the last two rows (flagged by the caller).
    """
    Z: np.ndarray
    Az: np.ndarray
    I: np.ndarray
    logI: np.ndarray = field(init=False)

    def __post_init__(self):
        self.Z = np.asarray(self.Z, float)
        self.Az = np.asarray(self.Az, float)
        self.logI = np.log(np.asarray(self.I, float))

    def __call__(self, Z_deg, Az_deg):
        Z_deg = np.asarray(Z_deg, float)
        Az_deg = np.mod(np.asarray(Az_deg, float), 360.0)
        dAz = self.Az[1] - self.Az[0]
        k = np.floor(Az_deg / dAz).astype(int) % self.Az.size
        k1 = (k + 1) % self.Az.size
        wa = (Az_deg - self.Az[k]) / dAz
        wa = np.where(wa < 0, wa + 360.0 / dAz, wa)
        row = lambda i: (1 - wa) * self.logI[i, k] + wa * self.logI[i, k1]  # noqa: E731
        j = np.clip(np.searchsorted(self.Z, Z_deg, side="right") - 1, 0, self.Z.size - 2)
        wz = (Z_deg - self.Z[j]) / (self.Z[j + 1] - self.Z[j])
        out = np.empty_like(Z_deg)
        for jj in np.unique(j):
            s = j == jj
            out[s] = (1 - wz[s]) * row(jj)[s] + wz[s] * row(jj + 1)[s]
        return np.exp(out)


def read_directions(path, column):
    """IntensityMap of ``column`` from a flux_directions.py directions.csv (vertical row replicated in Az)."""
    rows = list(csv.DictReader(open(path)))
    Zs = sorted({float(r["zenith_deg"]) for r in rows})
    Azs = sorted({float(r["azimuth_deg"]) for r in rows if float(r["zenith_deg"]) > 0})
    grid = np.empty((len(Zs), len(Azs)))
    for r in rows:
        z, a, v = float(r["zenith_deg"]), float(r["azimuth_deg"]), float(r[column])
        if z == 0.0:
            grid[0, :] = v
        else:
            grid[Zs.index(z), Azs.index(a)] = v
    return IntensityMap(np.array(Zs), np.array(Azs), grid)


# ------------------------------------------------------------------------------------------------- telescope
def _enu(Z_deg, Az_deg):
    Z, A = np.radians(Z_deg), np.radians(Az_deg)
    return np.array([np.sin(Z) * np.sin(A), np.sin(Z) * np.cos(A), np.cos(Z)])  # (east, north, up)


def axis_to_arrival(Zt_deg, Azt_deg, theta_p, phi_p):
    """Arrival-from (Z, Az) in degrees of directions at polar angle theta_p (rad) and azimuth phi_p (rad)
    around a telescope axis pointing to (Zt, Azt); Az geographic, clockwise from north."""
    ax = _enu(Zt_deg, Azt_deg)
    ref = np.array([0.0, 0.0, 1.0]) if Zt_deg > 1e-9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(ref, ax)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(ax, e1)
    st, ct = np.sin(theta_p), np.cos(theta_p)
    v = (np.outer(ct, ax) + np.outer(st * np.cos(phi_p), e1) + np.outer(st * np.sin(phi_p), e2))
    Z = np.degrees(np.arccos(np.clip(v[:, 2], -1.0, 1.0)))
    Az = np.mod(np.degrees(np.arctan2(v[:, 0], v[:, 1])), 360.0)
    return Z, Az


def telescope_rate(imap, Zt_deg, Azt_deg, a_cm, d_cm, n=400_000, seed=0, eps=1.0, z_grid_max=None):
    """Coincidence rate of two coaxial a x a squares at separation d pointing to (Zt, Azt).

    Monte Carlo: entry point uniform on the first square; direction with pdf ∝ cos(theta') inside the largest
    cone that can reach the second square (tan theta_max = sqrt(2) a / d); weight a^2 pi (1 - cos^2 theta_max).
    Returns G (cm^2 sr), rate_per_cm2 = ∫ I dG (I units × cm^2 sr), rate_hz (I in m^-2 s^-1 sr^-1, times eps),
    and the I-weighted fraction of accepted directions beyond the map's last zenith row.
    """
    rng = np.random.default_rng(seed)
    cmin = math.cos(math.atan(math.sqrt(2.0) * a_cm / d_cm))
    x = rng.uniform(-a_cm / 2, a_cm / 2, n)
    y = rng.uniform(-a_cm / 2, a_cm / 2, n)
    c = np.sqrt(cmin**2 + rng.uniform(0.0, 1.0, n) * (1.0 - cmin**2))
    phi = rng.uniform(0.0, 2 * np.pi, n)
    t = np.sqrt(1.0 - c**2) / c
    hit = (np.abs(x + d_cm * t * np.cos(phi)) <= a_cm / 2) & (np.abs(y + d_cm * t * np.sin(phi)) <= a_cm / 2)
    W0 = a_cm**2 * math.pi * (1.0 - cmin**2)
    Z, Az = axis_to_arrival(Zt_deg, Azt_deg, np.arccos(c[hit]), phi[hit])
    I = imap(Z, Az)
    rate_per_cm2 = W0 * I.sum() / n
    zmax = imap.Z[-1] if z_grid_max is None else z_grid_max
    beyond = float(I[Z > zmax].sum() / I.sum()) if I.size else 0.0
    return {"G_cm2sr": W0 * hit.mean(), "rate_per_cm2": rate_per_cm2,
            "rate_hz": eps * rate_per_cm2 * M2_PER_CM2, "frac_beyond_grid": beyond,
            "mean_Z_deg": float(np.average(Z, weights=I)) if I.size else float("nan")}


# ------------------------------------------------------------------------------------------------ statistics
def sigma_asymmetry(W, E):
    """Poisson standard error of A = (W - E)/(W + E): sqrt(4 W E / (W + E)^3)."""
    return math.sqrt(4.0 * W * E / (W + E) ** 3)


def total_counts_for_sigma(A, sigma):
    """N_W + N_E giving standard error sigma on A (equal live times): (1 - A^2)/sigma^2."""
    return (1.0 - A**2) / sigma**2


# ---------------------------------------------------------------------------------------- Störmer vs tracer
def stormer_rows(cutoffs_csv, site_key, epoch):
    from cutoff.coords import geodetic_to_cartesian_a, geodetic_up_unit
    from cutoff.field import IGRFField
    from cutoff.sites import load_site
    from cutoff.stormer import (dipole_axis_unit, dipole_M_GV, geomagnetic_latitude_deg,
                                stormer_cutoff_GV)

    site = load_site(site_key)
    fld = IGRFField(epoch)
    g10, g11, h11 = fld.g10_g11_h11_nT
    m_hat = dipole_axis_unit(g10, g11, h11)
    M = dipole_M_GV(g10, g11, h11)
    x20 = geodetic_to_cartesian_a(site.lat_deg, site.lon_deg, 20.0)
    r = float(np.linalg.norm(x20))
    lam = geomagnetic_latitude_deg(x20, m_hat)
    # azimuth of geomagnetic north (towards -m_hat) in the local geodetic frame
    phi, lmb = np.radians(site.lat_deg), np.radians(site.lon_deg)
    up = geodetic_up_unit(site.lat_deg, site.lon_deg)
    east = np.array([-np.sin(lmb), np.cos(lmb), 0.0])
    north = np.array([-np.sin(phi) * np.cos(lmb), -np.sin(phi) * np.sin(lmb), np.cos(phi)])
    pole = -m_hat - np.dot(-m_hat, up) * up
    delta_gm = math.degrees(math.atan2(np.dot(pole, east), np.dot(pole, north)))
    # dip (inclination) of the full IGRF field at the site surface
    x0 = geodetic_to_cartesian_a(site.lat_deg, site.lon_deg, site.alt_m / 1000.0)
    B = fld.B_T(x0)
    Bh = math.hypot(np.dot(B, east), np.dot(B, north))
    incl = math.degrees(math.atan2(-np.dot(B, up), Bh))
    dip_lat = math.degrees(math.atan(math.tan(math.radians(incl)) / 2.0))
    rows = []
    for rr in csv.DictReader(open(cutoffs_csv)):
        Z, Az = float(rr["zenith_deg"]), float(rr["azimuth_deg"])
        A_gm = Az - 90.0 - delta_gm  # clockwise from geomagnetic east (tests/test_tracer_symmetry.py convention)
        R_S = float(stormer_cutoff_GV(lam, r, M, Z, A_gm))
        R_C = float(rr["R_C_GV"])
        rows.append(dict(zenith_deg=Z, azimuth_deg=Az, R_C_IGRF_GV=R_C, R_Stormer_GV=R_S,
                         diff_GV=R_S - R_C, rel=(R_S - R_C) / R_C))
    meta = dict(geomagnetic_lat_deg=lam, geomagnetic_north_azimuth_deg=delta_gm, inclination_deg=incl,
                dip_lat_deg=dip_lat, r_start_a=r, M_GV=M)
    return rows, meta


# ------------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--directions", required=True, help="directions.csv of a flux_directions.py run")
    ap.add_argument("--cutoffs", required=True, help="cutoffs.csv of the cutoff_points.py --directions run")
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--a-cm", type=float, default=5.0, help="paddle side (CosmicWatch: 5x5x1 cm^3)")
    ap.add_argument("--d-cm", type=float, nargs="+", default=[10.0, 20.0, 30.0])
    ap.add_argument("--zenith", type=float, nargs="+", default=[15.0, 30.0, 45.0])
    ap.add_argument("--eps", type=float, default=1.0, help="coincidence efficiency (assumed)")
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--topic", default="feasibility-ew")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)

    from provenance import git_state, make_run_id, write_manifest

    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    maps = {"0p3": read_directions(args.directions, "I_gt0p3"), "1": read_directions(args.directions, "I_gt1")}
    tel = []
    for thr, imap in maps.items():
        for d in args.d_cm:
            vert = telescope_rate(imap, 0.0, 0.0, args.a_cm, d, args.n, args.seed, args.eps)
            for Zt in args.zenith:
                E = telescope_rate(imap, Zt, 90.0, args.a_cm, d, args.n, args.seed, args.eps)
                W = telescope_rate(imap, Zt, 270.0, args.a_cm, d, args.n, args.seed, args.eps)
                A = (W["rate_hz"] - E["rate_hz"]) / (W["rate_hz"] + E["rate_hz"])
                Rsum = W["rate_hz"] + E["rate_hz"]
                row = dict(threshold_GeV=thr.replace("p", "."), a_cm=args.a_cm, d_cm=d, zenith_deg=Zt,
                           G_cm2sr=E["G_cm2sr"], rate_vertical_hz=vert["rate_hz"], rate_E_hz=E["rate_hz"],
                           rate_W_hz=W["rate_hz"], A_model=A, mean_Z_E=E["mean_Z_deg"],
                           frac_beyond_grid=max(E["frac_beyond_grid"], W["frac_beyond_grid"]))
                for label, N in (("5sigma", 25.0 * (1 - A**2) / A**2),
                                 ("sigmaA_0.01", total_counts_for_sigma(A, 0.01)),
                                 ("sigmaA_0.005", total_counts_for_sigma(A, 0.005))):
                    row[f"hours_per_orientation_{label}"] = N / Rsum / SECONDS_PER_HOUR
                tel.append(row)
    with open(run_dir / "telescope.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tel[0]))
        w.writeheader(); w.writerows(tel)

    srows, meta = stormer_rows(args.cutoffs, args.site, args.epoch)
    with open(run_dir / "stormer_vs_igrf.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(srows[0]))
        w.writeheader(); w.writerows(srows)

    L = [f"# East–west feasibility at {args.site}, run {run_dir.name}", "",
         f"Inputs: {args.directions} (I map), {args.cutoffs} (IGRF-14 {args.epoch} tracer cutoffs). "
         f"Paddles {args.a_cm}×{args.a_cm} cm², eps = {args.eps}, MC n = {args.n}, seed {args.seed} "
         "(same seed for E and W: common random numbers). Model rates: muons above the threshold only, "
         "no bending in the atmosphere, no material, no building. No data read. No verdict.", "",
         "## Site geometry (IGRF-14 at the epoch)", "",
         f"- Centred-dipole geomagnetic latitude at 20 km: {meta['geomagnetic_lat_deg']:+.2f}°; "
         f"azimuth of geomagnetic north: {meta['geomagnetic_north_azimuth_deg']:+.2f}° (clockwise from N).",
         f"- Inclination of the full field at the site: {meta['inclination_deg']:+.2f}°; "
         f"dip latitude atan(tan I / 2): {meta['dip_lat_deg']:+.2f}°.", "",
         "## Telescope rates and asymmetry (A = (W − E)/(W + E), geographic E = Az 90, W = Az 270)", "",
         "| thr GeV/c | d cm | Z° | G cm² sr | R_vert Hz | R_E Hz | R_W Hz | A | frac Z>grid | h/orient. 5σ | "
         "h/orient. σA=0.01 | h/orient. σA=0.005 |", "|" + "---|" * 12]
    for r in tel:
        L.append(f"| {r['threshold_GeV']} | {r['d_cm']:.0f} | {r['zenith_deg']:.0f} | {r['G_cm2sr']:.3f} | "
                 f"{r['rate_vertical_hz']:.4f} | {r['rate_E_hz']:.4f} | {r['rate_W_hz']:.4f} | "
                 f"{r['A_model']:+.4f} | {r['frac_beyond_grid']:.3f} | "
                 f"{r['hours_per_orientation_5sigma']:.1f} | {r['hours_per_orientation_sigmaA_0.01']:.1f} | "
                 f"{r['hours_per_orientation_sigmaA_0.005']:.1f} |")
    L += ["", "Hours per orientation = live time each of E and W needs (simultaneous telescopes: wall time = that; "
          "one telescope alternating: twice). Statistical only.", "",
          "## Live time for other asymmetry values (rates of the 0.3 GeV/c map, Z = 30°)", "",
          "| d cm | R_E + R_W Hz | A = 0.03 5σ h | A = 0.05 5σ h | A = 0.10 5σ h | A = 0.15 5σ h |", "|---|---|---|---|---|---|"]
    for r in tel:
        if r["threshold_GeV"] == "0.3" and r["zenith_deg"] == 30.0:
            Rs = r["rate_E_hz"] + r["rate_W_hz"]
            hs = [25.0 * (1 - A**2) / A**2 / Rs / SECONDS_PER_HOUR for A in (0.03, 0.05, 0.10, 0.15)]
            L.append(f"| {r['d_cm']:.0f} | {Rs:.4f} | " + " | ".join(f"{h:.1f}" for h in hs) + " |")
    L += ["", "## Störmer (centred dipole) vs IGRF-14 tracer, same directions", "",
          "| Z° | Az° | R_C IGRF GV | R_Störmer GV | Störmer − IGRF GV | rel |", "|---|---|---|---|---|---|"]
    for s in srows:
        L.append(f"| {s['zenith_deg']:.0f} | {s['azimuth_deg']:.0f} | {s['R_C_IGRF_GV']:.2f} | "
                 f"{s['R_Stormer_GV']:.2f} | {s['diff_GV']:+.2f} | {s['rel']:+.3f} |")
    # parametric statistics (no data)
    L += ["", "## Parametric: barometric coefficient from 30 days of hourly bins (statistics only)", "",
          "sigma_beta ≈ (relative precision per hour) / (sigma_p sqrt(N_hours)); assumes pressure is the only "
          "regressor and the bins are independent (no temperature, no SiPM gain drift).", "",
          "| rate Hz | precision/h % | σβ (σp = 0.5 hPa) %/hPa | σβ (σp = 1) | σβ (σp = 2) |", "|---|---|---|---|---|"]
    nh = 30 * 24
    for R in (0.05, 0.3, 1.0, 3.0):
        p = 100.0 / math.sqrt(R * SECONDS_PER_HOUR)
        L.append(f"| {R} | {p:.2f} | " + " | ".join(f"{p / (sp * math.sqrt(nh)):.3f}" for sp in (0.5, 1.0, 2.0)) + " |")
    L += ["", "## Parametric: Forbush decrease in daily means (statistics only, after a perfect pressure correction)", "",
          "| rate Hz | precision/day % | signif. 1 % drop | 2 % | 3 % |", "|---|---|---|---|---|"]
    for R in (0.05, 0.3, 1.0, 3.0):
        p = 100.0 / math.sqrt(R * SECONDS_PER_DAY)
        sig = p * math.sqrt(2.0)  # difference of two daily means
        L.append(f"| {R} | {p:.3f} | " + " | ".join(f"{a / sig:.1f}σ" for a in (1.0, 2.0, 3.0)) + " |")
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")

    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"model": "MCEq map of flux_directions run; cutoff only; no muon bending; "
                                     "geometric acceptance only; Störmer centred dipole of IGRF-14", **meta},
                   outputs=["telescope.csv", "stormer_vs_igrf.csv", "summary.md"],
                   inputs=[Path(args.directions), Path(args.cutoffs)], seed=args.seed,
                   wall_time_s=time.perf_counter() - t0, start_state=start_state,
                   notes="Feasibility estimate for docs/decision.md; not a result.")
    print(run_dir)


if __name__ == "__main__":
    main()
