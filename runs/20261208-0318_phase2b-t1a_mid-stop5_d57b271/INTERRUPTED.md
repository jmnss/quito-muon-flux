# Corrida interrumpida (sin manifiesto)

- Lanzada el 2026-12-08 a las 03:18 desde el commit `d57b271` (criterios de comparación en ese commit y en LOG.md), con
  `tmp/night8/ss.sh`: `scripts/cutoff_points.py --grid tmp/day2/t1a_mid.csv --coeffs refs/igrf12/igrf12coeffs.txt
  --epochs 2015.0 --topic phase2b-t1a_mid-stop5 --n-workers 7 --start-factor 5` (parada por defecto, 5 GV).
- La máquina se apagó el 2026-12-09 a las 03:29 (`last -x`: shutdown 03:29, boot 11:41). El proceso murió después de
  escribir 19 de los 24 puntos en `cutoffs.csv` (registro: `tmp/night8/ss.err`). No llegó a escribir `manifest.json`.
- Los 19 puntos se conservan tal como quedaron. Los 5 restantes (45° N; 105–165° E) se calculan en una corrida aparte
  con los mismos parámetros (ver LOG.md, 2026-12-09, sesión de la tarde). Entre `d57b271` y el commit de esa corrida,
  `src/cutoff/` solo ganó la clase `EccentricDipoleField` y `scripts/cutoff_points.py` la opción `--internal eccentric`;
  los caminos de IGRF no cambian (`git diff d57b271 <commit> -- src scripts/cutoff_points.py`).
