# Field vs method effect on directional cutoffs (compare-directional-usfq)

Run `20261204-0257_compare-directional-usfq_48e0708`. field = IGRF traced / dipole traced − 1; method = dipole traced / Störmer formula − 1. ΔR in GV. Post-processing, no verdict.

| Z | ΔR_NS IGRF | ΔR_NS dipole traced | ΔR_NS Störmer | ΔR_EW IGRF | ΔR_EW dipole traced | ΔR_EW Störmer | field effect min / max | method effect min / max |
|---|---|---|---|---|---|---|---|---|
| 15 | +1.30 | +0.40 | -0.05 | +3.10 | +3.65 | +3.44 | -13.5 % / -6.7 % | +2.0 % / +5.8 % |
| 30 | +2.80 | +0.80 | -0.10 | +6.55 | +7.70 | +7.22 | -17.3 % / -3.0 % | +2.3 % / +12.0 % |
| 45 | +4.60 | +1.30 | -0.14 | +10.85 | +12.70 | +11.75 | -21.1 % / +0.9 % | +2.9 % / +21.9 % |
| 60 | +7.20 | +1.80 | -0.18 | +16.65 | +19.45 | +17.44 | -26.2 % / +6.4 % | +3.4 % / +35.6 % |

Vertical: IGRF 12.35, dipole traced 13.75, Störmer 13.40 GV.

## Code to code (ours vs OTSO, OTSO at dR 0.01 GV; ours at dR 0.05 GV)

- dipole: max |Δ| = 0.040 GV at (30.0, 90.0)
- IGRF: max |Δ| = 0.170 GV at (60.0, 180.0)

## Muon asymmetries (MCEq, cutoff of each direction; no muon bending in the atmosphere)

A_NS = (I_S − I_N)/(I_S + I_N), A_EW = (I_W − I_E)/(I_W + I_E); field = IGRF − dipole traced.

| I | Z | A_NS IGRF | A_NS dipole | A_NS field | A_EW IGRF | A_EW dipole | A_EW field |
|---|---|---|---|---|---|---|---|
| I_gt1 | 15 | +1.13 % | +0.41 % | +0.72 % | +2.87 % | +3.32 % | -0.45 % |
| I_gt1 | 30 | +2.26 % | +0.69 % | +1.57 % | +5.02 % | +6.33 % | -1.31 % |
| I_gt1 | 45 | +2.71 % | +0.74 % | +1.97 % | +6.50 % | +8.12 % | -1.63 % |
| I_gt1 | 60 | +2.45 % | +0.73 % | +1.72 % | +5.86 % | +7.56 % | -1.70 % |
| I_gt0p3 | 15 | +1.55 % | +0.53 % | +1.02 % | +3.86 % | +4.35 % | -0.50 % |
| I_gt0p3 | 30 | +3.01 % | +0.89 % | +2.12 % | +6.69 % | +8.11 % | -1.42 % |
| I_gt0p3 | 45 | +3.55 % | +0.94 % | +2.60 % | +8.35 % | +10.10 % | -1.75 % |
| I_gt0p3 | 60 | +3.06 % | +0.87 % | +2.19 % | +7.15 % | +8.97 % | -1.82 % |
