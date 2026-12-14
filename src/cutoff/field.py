"""Magnetic field models with a common interface: ``B_T(x_a) -> ndarray(3)``.

Positions are geocentric Cartesian in units of the IGRF reference radius a (Beggan2026, a = 6371.2 km);
fields are Cartesian, in tesla.

- ``DipoleField``: centred dipole, B = B0 (a/r)^3 [3 (m̂·r̂) r̂ − m̂]; equals IGRF truncated at degree 1 when
  m̂ = (g11, h11, g10)/B0 and B0 = sqrt(g10^2 + g11^2 + h11^2).
- ``IGRFField``: own spherical-harmonic evaluator. Gauss coefficients read with ``ppigrf.read_shc`` (never
  typed by hand); time interpolation linear in time between the file's nodes, as ``ppigrf.igrf_gc`` does
  (pandas ``interpolate(method="time")``). Schmidt semi-normalised Legendre functions with the same recursion
  as ``ppigrf.get_legendre``. B_phi uses P_n^m / sin(theta), computed by its own recursion, so the field is
  finite and continuous at the geographic poles.
"""
from __future__ import annotations

import math
from typing import Protocol

import numpy as np
import pandas as pd
from ppigrf.ppigrf import read_shc, shc_fn, yearfrac_to_datetime

from .stormer import dipole_axis_unit


def read_igrf_coeffs_txt(path):
    """Read the official ``igrfNNcoeffs.txt`` table (e.g. refs/igrf12/igrf12coeffs.txt) into the same structure
    as ``ppigrf.read_shc``: two DataFrames (g, h) indexed by node date, columns (n, m), in nT (h[n, 0] = 0).
    The final secular-variation column (nT/yr, e.g. "2015-20") becomes one extra node 5 years after the last
    main-field node (last + 5·SV), so time interpolation is the linear SV extrapolation the IGRF intends."""
    rows, years = [], None
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].startswith("#") or parts[0] == "c/s":
                continue
            if parts[0] == "g/h":
                years = [float(v) for v in parts[3:-1]]        # last header entry is the SV label
                continue
            rows.append((parts[0], int(parts[1]), int(parts[2]), [float(v) for v in parts[3:]]))
    if years is None:
        raise ValueError(f"no 'g/h n m' header in {path}")
    dates = [pd.Timestamp(f"{int(y)}-01-01") for y in years] + [pd.Timestamp(f"{int(years[-1]) + 5}-01-01")]
    nmax = max(n for _, n, _, _ in rows)
    cols = pd.MultiIndex.from_tuples([(n, m) for n in range(1, nmax + 1) for m in range(n + 1)])
    g = pd.DataFrame(0.0, index=pd.DatetimeIndex(dates), columns=cols)
    h = g.copy()
    for kind, n, m, vals in rows:
        main, sv = vals[:-1], vals[-1]
        (g if kind == "g" else h).loc[:, (n, m)] = main + [main[-1] + 5.0 * sv]
    return g, h


class Field(Protocol):
    def B_T(self, x_a: np.ndarray) -> np.ndarray: ...


class DipoleField:
    """Centred dipole with moment direction ``m_unit`` and equatorial surface field ``B0_T`` (at r = a)."""

    def __init__(self, m_unit, B0_T: float):
        m = np.asarray(m_unit, dtype=float)
        self.m_unit = m / np.linalg.norm(m)
        self.B0_T = float(B0_T)

    def B_T(self, x_a) -> np.ndarray:
        x = np.asarray(x_a, dtype=float)
        r = math.sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])
        r_hat = x / r
        return self.B0_T / r**3 * (3.0 * np.dot(self.m_unit, r_hat) * r_hat - self.m_unit)


class EccentricDipoleField:
    """Schmidt eccentric dipole: the epoch's centred dipole (same moment) translated to ``offset_a`` (units of a).

    LaundalRichmond2017, Sect. 3.3, eqs 23-32 (checked against the PDF, arXiv p. 10): offset = (eta, zeta, xi) in
    units of the reference radius, from the first eight Gauss coefficients."""

    def __init__(self, centred: DipoleField, offset_a):
        self.m_unit = centred.m_unit
        self.B0_T = centred.B0_T
        self.offset_a = np.asarray(offset_a, dtype=float)
        self._cd = centred

    def B_T(self, x_a) -> np.ndarray:
        return self._cd.B_T(np.asarray(x_a, dtype=float) - self.offset_a)


class IGRFField:
    """IGRF evaluated at a fixed decimal-year epoch (default file: ppigrf's IGRF14.shc)."""

    def __init__(self, epoch_year: float, shc_path: str | None = None, max_degree: int = 13):
        self.epoch_year = float(epoch_year)
        self.shc_path = str(shc_path or shc_fn)
        if self.shc_path.endswith(".txt"):
            g, h = read_igrf_coeffs_txt(self.shc_path)
        else:
            g, h = read_shc(self.shc_path)
        t_first, t_last = g.index[0], g.index[-1]
        t = yearfrac_to_datetime(np.array([self.epoch_year]))[0]
        if not (t_first <= t <= t_last):
            raise ValueError(f"epoch {self.epoch_year} outside coefficient file range "
                             f"{t_first.date()}..{t_last.date()} ({self.shc_path})")
        # linear interpolation in time between bracketing nodes (same as pandas interpolate(method="time"))
        idx = g.index
        j = int(idx.searchsorted(t, side="right")) - 1
        if idx[j] == t:
            grow, hrow = g.iloc[j], h.iloc[j]
        else:
            t0, t1 = idx[j], idx[j + 1]
            w = (t - t0) / (t1 - t0)
            grow = g.iloc[j] * (1.0 - w) + g.iloc[j + 1] * w
            hrow = h.iloc[j] * (1.0 - w) + h.iloc[j + 1] * w
        nmax_file = max(n for n, _ in g.columns)
        self.max_degree = int(min(max_degree, nmax_file))
        N = self.max_degree
        self._g = [[0.0] * (N + 1) for _ in range(N + 1)]
        self._h = [[0.0] * (N + 1) for _ in range(N + 1)]
        for (n, m) in g.columns:
            if 1 <= n <= N:
                self._g[n][m] = float(grow[(n, m)])
                self._h[n][m] = float(hrow[(n, m)])
        self._K, self._S = self._recursion_constants(N)

    @staticmethod
    def _recursion_constants(N):
        K = [[0.0] * (N + 1) for _ in range(N + 1)]
        S = [[0.0] * (N + 1) for _ in range(N + 1)]
        S[0][0] = 1.0
        for n in range(1, N + 1):
            for m in range(0, n + 1):
                if n > 1:
                    K[n][m] = ((n - 1) ** 2 - m**2) / ((2 * n - 1) * (2 * n - 3))
                if m == 0:
                    S[n][0] = S[n - 1][0] * (2.0 * n - 1) / n
                else:
                    S[n][m] = S[n][m - 1] * math.sqrt((n - m + 1) * ((m == 1) + 1.0) / (n + m))
        return K, S

    @property
    def g10_g11_h11_nT(self) -> tuple[float, float, float]:
        return self._g[1][0], self._g[1][1], self._h[1][1]

    def dipole(self) -> DipoleField:
        g10, g11, h11 = self.g10_g11_h11_nT
        B0_T = math.sqrt(g10 * g10 + g11 * g11 + h11 * h11) * 1e-9
        return DipoleField(dipole_axis_unit(g10, g11, h11), B0_T)

    def eccentric_offset_a(self) -> np.ndarray:
        """(eta, zeta, xi) of LaundalRichmond2017 eqs 26-32: geocentric x, y, z of the ED centre, in units of a."""
        if self.max_degree < 2:
            raise ValueError("the eccentric dipole needs the degree-2 coefficients (max_degree >= 2)")
        g, h = self._g, self._h
        g10, g11, h11 = g[1][0], g[1][1], h[1][1]
        g20, g21, h21, g22, h22 = g[2][0], g[2][1], h[2][1], g[2][2], h[2][2]
        B02 = g10 * g10 + g11 * g11 + h11 * h11
        r3 = math.sqrt(3.0)
        L0 = 2.0 * g10 * g20 + r3 * (g11 * g21 + h11 * h21)
        L1 = -g11 * g20 + r3 * (g10 * g21 + g11 * g22 + h11 * h22)
        L2 = -h11 * g20 + r3 * (g10 * h21 - h11 * g22 + g11 * h22)
        E = (L0 * g10 + L1 * g11 + L2 * h11) / (4.0 * B02)
        return np.array([(L1 - g11 * E), (L2 - h11 * E), (L0 - g10 * E)]) / (3.0 * B02)

    def eccentric_dipole(self) -> EccentricDipoleField:
        return EccentricDipoleField(self.dipole(), self.eccentric_offset_a())

    def B_T(self, x_a) -> np.ndarray:
        x, y, z = (float(v) for v in x_a)
        rho = math.hypot(x, y)
        r = math.hypot(rho, z)
        ct, st = z / r, rho / r
        if rho > 0.0:
            cp, sp = x / rho, y / rho
        else:                      # on the polar axis: any phi is valid; use phi = 0 consistently
            cp, sp = 1.0, 0.0
        N, K, S, G, H = self.max_degree, self._K, self._S, self._g, self._h
        # unnormalised P, dP/dtheta and Q = P/sin(theta) (m >= 1), Wertz recursion as in ppigrf.get_legendre
        P = [[0.0] * (N + 1) for _ in range(N + 1)]
        dP = [[0.0] * (N + 1) for _ in range(N + 1)]
        Q = [[0.0] * (N + 1) for _ in range(N + 1)]
        P[0][0] = 1.0
        for n in range(1, N + 1):
            for m in range(0, n + 1):
                if n == m:
                    P[n][n] = st * P[n - 1][n - 1]
                    dP[n][n] = st * dP[n - 1][n - 1] + ct * P[n - 1][n - 1]
                    Q[n][n] = P[n - 1][n - 1]
                else:
                    P[n][m] = ct * P[n - 1][m] - K[n][m] * P[n - 2][m] if n > 1 else ct * P[0][0]
                    dP[n][m] = (ct * dP[n - 1][m] - st * P[n - 1][m] - K[n][m] * dP[n - 2][m]) if n > 1 \
                        else -st * P[0][0]
                    if m >= 1:
                        Q[n][m] = ct * Q[n - 1][m] - K[n][m] * Q[n - 2][m]
        # cos(m phi), sin(m phi) by recurrence
        cm, sm = [1.0] * (N + 1), [0.0] * (N + 1)
        for m in range(1, N + 1):
            cm[m] = cm[m - 1] * cp - sm[m - 1] * sp
            sm[m] = sm[m - 1] * cp + cm[m - 1] * sp
        inv_r = 1.0 / r
        Br = Bt = Bp = 0.0
        rn = inv_r * inv_r          # (a/r)^(n+2) starting at n = 0
        for n in range(1, N + 1):
            rn *= inv_r
            for m in range(0, n + 1):
                s = S[n][m]
                gc = G[n][m] * cm[m] + H[n][m] * sm[m]
                Br += (n + 1) * rn * s * P[n][m] * gc
                Bt -= rn * s * dP[n][m] * gc
                if m:
                    Bp -= rn * m * s * Q[n][m] * (H[n][m] * cm[m] - G[n][m] * sm[m])
        # spherical -> Cartesian (nT -> T)
        Bx = (Br * st + Bt * ct) * cp - Bp * sp
        By = (Br * st + Bt * ct) * sp + Bp * cp
        Bz = Br * ct - Bt * st
        return np.array([Bx, By, Bz]) * 1e-9
