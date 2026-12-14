# docs/rigor.md: trazabilidad y convergencia (referenciado desde CLAUDE.md)

## manifest.json (uno por corrida, en runs/<run_id>/)
```json
{
  "run_id": "20261126-2300_cutoff-dipole_a1b2c3d",
  "git_commit": "a1b2c3d...", "git_dirty": false, "branch": "main",
  "command": "python -m cutoff.run --config runs/<run_id>/config.yaml",
  "config": "config.yaml (copia exacta)",
  "packages": {"python": "3.13.x", "numpy": "...", "scipy": "...", "ppigrf": "...", "MCEq": null},
  "physics": {
    "field_model": "IGRF-14 | dipole", "field_epoch": "decimal year",
    "rigidity_range_GV": [null, null], "rigidity_step_GV": null,
    "integrator": "...", "step_control": "...",
    "escape_criterion": "...", "forbidden_criterion": "...",
    "atmosphere": null, "hadronic_model": null, "primary_flux": null,
    "zenith_deg": 0.0, "azimuth_deg": null,
    "site": "clave en config/sites.yaml (coordenadas copiadas de ahí)"
  },
  "seed": null,
  "inputs_sha256": {"refs/...": "..."},
  "outputs": ["..."],
  "wall_time_s": 0, "peak_rss_MB": 0,
  "status": "ok | failed | partial", "notes": ""
}
```
Si un campo no aplica, pon `null`; nunca lo omitas en silencio.

## Figuras
`provenance.save_fig(fig, name, run_id)` guarda `figures/<name>.pdf` y `figures/<name>.json` con `run_id`,
`git_commit`, el script que la generó y los archivos de datos que usó. Antes de escribir código de figuras, revisa la skill `dataviz`.

## Protocolo de convergencia
1. Define la cantidad de interés (por ejemplo, la rigidez de corte en GV) y su tolerancia antes de correr.
2. Corre al menos 3 niveles: paso de integración h, h/2 y h/4; o resolución de rigidez Δ, Δ/2 y Δ/4.
3. Reporta la tabla nivel → valor → delta respecto al nivel anterior y, si aplica, el orden observado
   p = log(|f1−f2|/|f2−f3|)/log(2).
4. No decidas si el resultado converge: eso lo decide José Miguel.

## Compuerta de novedad (literature/novelty.md)
Para cada trabajo cercano anota: título, autores, año, enlace o DOI, qué hace, en qué se diferencia de nuestra
pregunta, y el estado `[NO VERIFICADO]` hasta que José Miguel lo cambie a `[VERIFICADO]`. Si haces búsquedas web,
incluye el enlace exacto encontrado y nunca completes metadatos de memoria.

## Estructura del repo
```
andean-muon-flux/
├── CLAUDE.md  STATE.md  LOG.md  NEXT.md  HANDOFF.md  TONIGHT.md  README.md  pyproject.toml
├── .claude/      settings.json  hooks/guard.py   (no se tocan)
├── config/       sites.yaml (solo valores dados por José Miguel)
├── docs/         plan.md  NOTES.md  references.md  rigor.md
├── literature/   pdfs/  notes/  novelty.md
├── refs/         tablas de referencia (solo lectura)
├── data/raw/     datos de detectores (vacío; sin autorización todavía; ignorado por git)
├── src/cutoff/   Störmer, campo (dipolo/IGRF), trazador, búsqueda de rigidez
├── src/flux/     (fase 3) MCEq
├── src/provenance/  save_fig, write_manifest
├── tests/        casos analíticos y regresiones
├── notebooks/    exploración y figuras
├── runs/         <run_id>/ (salidas grandes ignoradas por git)
├── figures/
└── trash/        en lugar de rm (ignorado por git)
```

## .gitignore mínimo
```
.venv/
data/**
!data/raw/.gitkeep
runs/**/*.h5
runs/**/*.npy
trash/
tmp/
STOP
```
