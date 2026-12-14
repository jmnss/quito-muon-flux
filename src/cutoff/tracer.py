"""Relativistic back-tracer of a charged particle in a static magnetic field (docs/NOTES.md, "Integrador" and
"Criterios de trayectoria").

State: position x (units of a = 6371.2 km) and unit direction û, integrated in the arc length ŝ = s/a.
In a static magnetic field |p| is constant, so with rigidity R = pc/(Ze) (volts):

    dx/dŝ = û,        dû/dŝ = charge_sign · (c·a / R_V) · (û × B_T)

(Lorentz force dp/dt = q v × B divided by |p| v). Back-tracing = reversed charge (charge_sign = −1 for a
proton) and reversed direction (û = outward vertical at the site). Integrator: ``solve_ivp(method="DOP853")``.

Fates: "allowed" (r ≥ r_escape_a), "forbidden_crash" (back below the crash surface after leaving it),
"forbidden_trapped" (ŝ reaches s_max_a without escape or crash).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.integrate import solve_ivp

from .constants import A_REF_KM, A_REF_M, C_M_S
from .coords import geodetic_altitude_km

Fate = Literal["allowed", "forbidden_crash", "forbidden_trapped"]


@dataclass
class TraceResult:
    fate: Fate
    s_final_a: float
    n_steps: int
    max_abs_u_drift: float          # max | |û| − 1 | over the accepted steps
    x_final_a: np.ndarray


def trace(field, x0_a, u0, rigidity_GV, charge_sign=-1, *, rtol=1e-8, atol=1e-10, s_max_a=1000.0,
          r_escape_a=25.0, crash_alt_km=20.0, earth="ellipsoid", max_step_a=0.05) -> TraceResult:
    """Integrate one trajectory. ``earth``: "ellipsoid" (geodetic altitude < crash_alt_km), "sphere"
    (r < 1 + crash_alt_km / a) or "none" (no crash surface; for tests in non-terrestrial fields)."""
    x0 = np.asarray(x0_a, dtype=float)
    u = np.asarray(u0, dtype=float)
    u = u / np.linalg.norm(u)
    k = charge_sign * C_M_S * A_REF_M / (rigidity_GV * 1e9)   # (c·a/R) in 1/(T·a) units

    def rhs(s, y):
        B = field.B_T(y[:3])
        uu = y[3:]
        return np.concatenate((uu, k * np.cross(uu, B)))

    def escape(s, y):
        return np.sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]) - r_escape_a
    escape.terminal, escape.direction = True, 1.0

    events = [escape]
    if earth == "sphere":
        r_crash = 1.0 + crash_alt_km / A_REF_KM

        def crash(s, y):
            return np.sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]) - r_crash
    elif earth == "ellipsoid":
        def crash(s, y):
            return geodetic_altitude_km(y[:3]) - crash_alt_km
    elif earth == "none":
        crash = None
    else:
        raise ValueError(f"unknown earth model {earth!r}")
    if crash is not None:
        # Only downward crossings count: the start lies on the crash surface (g = 0 at ŝ = 0) and moves up,
        # so the start can never register as a crash (Review Focus 2, docs/plan.md).
        crash.terminal, crash.direction = True, -1.0
        events.append(crash)

    sol = solve_ivp(rhs, (0.0, s_max_a), np.concatenate((x0, u)), method="DOP853", rtol=rtol, atol=atol,
                    max_step=max_step_a, events=events)
    if sol.status == -1:
        raise RuntimeError(f"integration failed: {sol.message}")
    if sol.t_events[0].size:
        fate: Fate = "allowed"
    elif crash is not None and sol.t_events[1].size:
        fate = "forbidden_crash"
    else:
        fate = "forbidden_trapped"
    ys = sol.y
    drift = float(np.max(np.abs(np.linalg.norm(ys[3:], axis=0) - 1.0)))
    return TraceResult(fate, float(sol.t[-1]), int(sol.t.size - 1), drift, ys[:3, -1].copy())
