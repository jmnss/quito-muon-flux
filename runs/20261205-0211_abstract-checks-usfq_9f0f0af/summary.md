# Abstract checks (abstract-checks-usfq)

Run `20261205-0211_abstract-checks-usfq_9f0f0af`. Post-processing of `20261204-0212_otso-skymap-fine-usfq_a09ed8b` (OTSO, dR 0.01 GV, our IGRF-14 and centred-dipole coefficients, epoch 2027.0). No verdict.

## T3: field effect = R_C(IGRF) / R_C(dipole) − 1, OTSO fine grid (15° azimuth)

| Z | n Az | max (raise) | at Az | min (lowering) | at Az |
|---|---|---|---|---|---|
| 15 | 24 | -6.7 % | 0 | -13.7 % | 165 |
| 30 | 24 | -3.0 % | 0 | -17.6 % | 180 |
| 45 | 24 | +1.1 % | 0 | -22.2 % | 165 |
| 60 | 24 | +6.4 % | 0 | -29.0 % | 165 |
| 75 | 24 | +14.6 % | 0 | -42.8 % | 165 |

## T4: ours − OTSO (same coefficients), over the directions both codes computed

| field | n | max |Δ| (GV) | at (Z, Az) | RMS (GV) | mean (GV) |
|---|---|---|---|---|---|
| IGRF-14 | 33 | 0.170 | (60, 180) | 0.046 | +0.029 |
| centred dipole | 33 | 0.040 | (30, 90) | 0.026 | +0.021 |

Our tracer at dR 0.05 GV (input-run manifests); OTSO at dR 0.01 GV.
