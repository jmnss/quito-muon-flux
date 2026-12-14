# OTSO directional cutoffs, usfq_cumbaya, epoch 2027.0

Run `20261203-2224_otso-directional-usfq_c7ae116`. R_C in GV; OTSO at dR = 0.01 GV unless stated. Diagnostic, no verdict.

## Azimuth convention check (dipole_ours, Z = max)

R_C(Az 90) = 29.45, R_C(Az 270) = 9.96; Störmer formula: 27.11, 9.67.

## N–S = R(Az 0) − R(Az 180) and E–W = R(Az 90) − R(Az 270), GV

| Z | ours IGRF N–S | OTSO igrf_ours N–S | OTSO igrf_otso N–S | OTSO dipole N–S | Störmer N–S | ours IGRF E–W | OTSO igrf_ours E–W | OTSO dipole E–W | Störmer E–W |
|---|---|---|---|---|---|---|---|---|---|
| 15 | +1.30 | +1.30 | +1.30 | +0.39 | -0.05 | +3.10 | +3.08 | +3.63 | +3.44 |
| 30 | +2.80 | +2.84 | +2.84 | +0.80 | -0.10 | +6.55 | +6.52 | +7.70 | +7.22 |
| 45 | +4.60 | +4.69 | +4.71 | +1.28 | -0.14 | +10.85 | +10.82 | +12.71 | +11.75 |
| 60 | +7.20 | +7.37 | +7.37 | +1.82 | -0.18 | +16.65 | +16.69 | +19.49 | +17.44 |

## Max |ours IGRF − OTSO igrf_ours| over directions, by OTSO dR

- dR = 0.05 GV: 0.150 GV
- dR = 0.02 GV: 0.120 GV
- dR = 0.01 GV: 0.170 GV

Timings (s): igrf_ours_dR0.05 7.0, igrf_ours_dR0.02 15.6, igrf_ours_dR0.01 31.8, dipole_ours_dR0.05 3.1, dipole_ours_dR0.02 7.4, dipole_ours_dR0.01 14.6, igrf_otso_dR0.05 6.2, igrf_otso_dR0.02 16.1, igrf_otso_dR0.01 33.0
