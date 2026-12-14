"""Physical constants and reference values (sources in docs/NOTES.md).

- Speed of light and elementary charge: CODATA via ``scipy.constants``.
- IGRF reference radius a = 6371.2 km: Beggan2026, p. 2 (IGRF-14 paper).
"""
import scipy.constants as _sc

A_REF_KM = 6371.2          # IGRF reference radius a, km (Beggan2026 p. 2)
A_REF_M = A_REF_KM * 1e3   # same, m
C_M_S = _sc.c              # speed of light, m/s (CODATA, exact)
E_C = _sc.e                # elementary charge, C (CODATA, exact)
