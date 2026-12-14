"""Descending rigidity scan and cutoff rigidities (docs/NOTES.md, "Barrido en rigidez").

The scan runs on the grid R_i = (n0 − i)·ΔR, n0 = ceil(R_start/ΔR) (integer indices: no accumulated float
drift), from the start down until ``forbidden_run_GV`` of consecutive forbidden trajectories has been seen
(round(forbidden_run_GV/ΔR) + 1 points: 101 for 1.00 GV at 0.01 GV).

Cutoffs (SmartShea2019 p. 2; Cooke1985 pp. 330-331; Kruchinin2025 p. 120 "Reff = Ru – nallowed ΔR"):
R_U = lowest allowed rigidity above the first (highest) forbidden one; R_L = lowest allowed rigidity of the
scan; R_C = R_U − ΔR · (number of allowed points below R_U). Trapped trajectories count as forbidden.

Stop rule (docs/NOTES.md, 2026-12-07): the penumbra can hold forbidden gaps wider than 1 GV, so production scans pass
``forbidden_run_GV=FORBIDDEN_RUN_GV``. The argument's own default (1.0) is the approved value of 2026-11-29, kept because
tests/test_scan.py pins it.
"""
from __future__ import annotations

import csv
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field as dc_field
from functools import partial
from pathlib import Path

import numpy as np

from .tracer import trace

# Wider than every penumbra (R_U − R_L) of OTSO's USFQ sky maps, scanned to 0 GV: max 4.27 GV at (75, 315)
# (runs/20261204-0212_otso-skymap-fine-usfq_a09ed8b; tests/test_scan.py).
FORBIDDEN_RUN_GV = 5.0


@dataclass
class ScanResult:
    rigidities_GV: np.ndarray
    fates: list[str]
    n_trapped: int
    dR_GV: float
    s_final_a: list[float] = dc_field(default_factory=list)
    n_steps: list[int] = dc_field(default_factory=list)
    max_abs_u_drift: list[float] = dc_field(default_factory=list)


def _one(R_GV, trace_fn, field, x0_a, u0, trace_kw):
    r = trace_fn(field, x0_a, u0, R_GV, **trace_kw)
    return r.fate, r.s_final_a, r.n_steps, r.max_abs_u_drift


def scan_rigidity(field, x0_a, u0, R_start_GV, dR_GV=0.01, forbidden_run_GV=1.0, n_workers=1, *,
                  trace_fn=trace, chunk=None, **trace_kw) -> ScanResult:
    n0 = math.ceil(round(R_start_GV / dR_GV, 9))
    n_run = int(round(forbidden_run_GV / dR_GV)) + 1
    chunk = chunk or max(1, 4 * n_workers)
    work = partial(_one, trace_fn=trace_fn, field=field, x0_a=x0_a, u0=u0, trace_kw=trace_kw)
    R, fates, s_fin, steps, drift = [], [], [], [], []
    run, i, done = 0, 0, False
    pool = ProcessPoolExecutor(n_workers) if n_workers > 1 else None
    try:
        while not done and n0 - i > 0:
            idx = list(range(i, min(i + chunk, n0)))
            Rs = [(n0 - j) * dR_GV for j in idx]
            out = list(pool.map(work, Rs)) if pool else [work(r) for r in Rs]
            for Rj, (fate, s, n, d) in zip(Rs, out):
                if not R and fate != "allowed":
                    raise ValueError(f"start rigidity not allowed: {Rj:.4f} GV is {fate}")
                R.append(Rj); fates.append(fate); s_fin.append(s); steps.append(n); drift.append(d)
                run = run + 1 if fate != "allowed" else 0
                if run >= n_run:
                    done = True
                    break
            i += len(idx)
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    return ScanResult(np.array(R), fates, sum(f == "forbidden_trapped" for f in fates), dR_GV, s_fin, steps, drift)


def cutoffs(scan: ScanResult, min_allowed_above_GV: float | None = None) -> dict:
    """R_U, R_L, R_C of a descending scan. If ``min_allowed_above_GV`` is given, the scan must have at least that span
    of consecutive allowed rigidities from the start down to R_U (R_start − R_U), so that a start inside an allowed
    band of the penumbra cannot pass unnoticed (docs/NOTES.md, review of 2b, 2026-12-02)."""
    allowed = np.array([f == "allowed" for f in scan.fates])
    R = scan.rigidities_GV
    if not allowed.any() or allowed.all():
        raise ValueError("scan has no allowed/forbidden transition")
    i_first_forbidden = int(np.argmin(allowed))          # first False in descending order
    if i_first_forbidden == 0:
        raise ValueError(f"start rigidity not allowed: {R[0]:.4f} GV is {scan.fates[0]}")
    R_U = float(R[i_first_forbidden - 1])
    if min_allowed_above_GV is not None and float(R[0]) - R_U < min_allowed_above_GV - 1e-9:
        raise ValueError(f"allowed margin above R_U too small: {float(R[0]) - R_U:.4f} GV < {min_allowed_above_GV} GV "
                         f"(start {float(R[0]):.4f} GV may lie inside the penumbra; raise the start factor)")
    below = allowed[i_first_forbidden:]
    R_L = float(R[allowed][-1])
    R_C = R_U - scan.dR_GV * int(below.sum())
    return {"R_U_GV": R_U, "R_L_GV": R_L, "R_C_GV": R_C}


def save_scan_csv(scan: ScanResult, path) -> Path:
    path = Path(path)
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["rigidity_GV", "fate", "s_final_a", "n_steps", "max_abs_u_drift"])
        for k, (R, f) in enumerate(zip(scan.rigidities_GV, scan.fates)):
            s = scan.s_final_a[k] if scan.s_final_a else ""
            n = scan.n_steps[k] if scan.n_steps else ""
            d = scan.max_abs_u_drift[k] if scan.max_abs_u_drift else ""
            w.writerow([f"{R:.2f}" if scan.dR_GV >= 0.01 else f"{R:.4f}", f, s, n, d])
    return path
