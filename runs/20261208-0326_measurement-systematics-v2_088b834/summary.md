# Alignment and pressure leakage into the asymmetries (I_gt1)

Run `20261208-0326_measurement-systematics-v2_088b834`. Point directions, no acceptance, no building. Tolerance = error giving a shift of 0.1 % (absolute) in A.

| pair | Z | A IGRF (%) | A dipole (%) | IGRF − dipole (%) | dlnI/dZ below / above (%/deg) | tilt (%/deg) | azimuth (%/deg) | tilt tol. (deg) | azimuth tol. (deg) |
|---|---|---|---|---|---|---|---|---|---|
| NS | 30 | +2.26 | +0.69 | +1.57 | -1.83 / -1.91 | +1.87 | +0.090 | 0.052 | 1.11 |
| NS | 45 | +2.74 | +0.74 | +2.01 | -3.32 / -3.50 | +3.41 | +0.112 | 0.029 | 0.89 |
| NS | 60 | +2.49 | +0.73 | +1.76 | -6.07 / nan | +6.06 | +0.101 | 0.016 | 0.99 |
| EW | 30 | +5.02 | +6.33 | -1.31 | -1.87 / -1.97 | +1.91 | -0.035 | 0.051 | 2.71 |
| EW | 45 | +6.50 | +8.12 | -1.63 | -3.41 / -3.54 | +3.46 | -0.055 | 0.028 | 1.77 |
| EW | 60 | +5.86 | +7.56 | -1.70 | -6.13 / nan | +6.11 | -0.058 | 0.016 | 1.69 |

Pressure, worst phase of waves (amplitude hPa, period h) [(1.2, 12.0), (1.8, 24.0)], whole days:

| block (h) | worst dP (hPa) | shift, beta -0.1 %/hPa (%) | shift, beta -0.16 %/hPa (%) |
|---|---|---|---|
| 1 | 0.000 | 0.000 | 0.000 |
| 2 | 0.000 | 0.000 | 0.000 |
| 3 | 0.000 | 0.000 | 0.000 |
| 6 | 1.528 | 0.076 | 0.122 |
| 12 | 2.292 | 0.115 | 0.183 |

Declination (IGRF, usfq_cumbaya, 2027): -5.15 deg. Shift of A if magnetic north is taken as geographic north:

| pair | Z | shift (%) |
|---|---|---|
| NS | 30 | -0.47 |
| NS | 45 | -0.58 |
| NS | 60 | -0.52 |
| EW | 30 | +0.16 |
| EW | 45 | +0.25 |
| EW | 60 | +0.27 |

var/mean of n Poisson blocks of one orientation, 99 % two-sided interval:

| n | low | high |
|---|---|---|
| 15 | 0.291 | 2.237 |
| 35 | 0.485 | 1.734 |
| 139 | 0.717 | 1.337 |

Over 5 models, min–max (not a confidence interval):

| pair | Z | A IGRF (%) | A dipole (%) | IGRF − dipole (%) |
|---|---|---|---|---|
| NS | 30 | +1.92 to +2.30 | +0.58 to +0.71 | +1.33 to +1.59 |
| NS | 45 | +2.29 to +2.82 | +0.61 to +0.76 | +1.68 to +2.06 |
| NS | 60 | +2.03 to +2.60 | +0.59 to +0.76 | +1.43 to +1.84 |
| EW | 30 | +4.27 to +5.12 | +5.36 to +6.45 | -1.34 to -1.09 |
| EW | 45 | +5.44 to +6.68 | +6.79 to +8.28 | -1.63 to -1.33 |
| EW | 60 | +4.79 to +5.96 | +6.20 to +7.58 | -1.70 to -1.35 |
