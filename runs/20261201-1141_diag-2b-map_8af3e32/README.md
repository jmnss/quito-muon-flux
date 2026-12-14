# Exploratory diagnostic (not a validation), 2026-12-01 11:41

OTSO 1.3.15 (RK4, 1 % of the gyro period; our IGRF-12 coefficients, epoch 2015.0) on a 1-degree grid
(lat -7..7, lon 266..304 E; 585 points, grid_1deg.csv), scan 16 -> 9 GV, dR = 0.01 GV.
Produced with `--runs-dir tmp/diag` and moved to runs/ afterwards (the manifest's paths say tmp/diag).
Purpose: check whether SmartShea2019 Table 1B (refs/, read-only) corresponds to our field at shifted locations.
analyze_shift.py (bilinear interpolation, uniform shift search |dlat| <= 1.5, |dlon| <= 3 deg) -> shift_analysis.txt.
No interpretation (rule 6); the 2b gate is unchanged and decided by JMN.
