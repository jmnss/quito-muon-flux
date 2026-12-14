# Directional geomagnetic shielding at Quito and its imprint on cosmic-ray muons

Code, runs and figures behind the eSPACE 2027 poster *"Directional geomagnetic shielding at Quito: IGRF-14 versus the
dipole approximation and its imprint on the cosmic-ray muon flux"* (José Miguel Navas and Edgar Carrera Jarrín,
Universidad San Francisco de Quito USFQ).

We back-trace cosmic rays in IGRF-14 to obtain the cutoff rigidity for each arrival direction at USFQ, Quito (2320 m
a.s.l., epoch 2027.0). We compare it with the Störmer formula, a traced centred dipole, an eccentric dipole and IGRF-14
truncated by degree, and pass the cutoffs to MCEq to predict the north–south muon asymmetry.

## Main results

| Quantity | Value | Run (`runs/…`) |
|---|---|---|
| North − south cutoff at 60° zenith, IGRF-14 | +7.4 GV | `20261204-0212_otso-skymap-fine-usfq_a09ed8b`, `20261208-0200_conv-stop5-dR0.01-igrf-usfq_6cf97b1` |
| Same, traced centred dipole | +1.8 GV | `20261209-1146_conv-stop5-dR0.01-dipole-usfq_764ac76` |
| Same, eccentric dipole | +1.7 GV | `20261209-0227_cutoff-eccentric-usfq_610bfe4` |
| Share of the excess over the dipole, degree ≤ 2 / ≤ 3 | 54 % / 90 % | `20261205-2147_otso-degree-truncation-usfq_b628a7d` |
| Muon asymmetry above 1 GeV/c, 30–60° zenith (GSF primaries) | 2.2–2.8 % | `20261208-0243_model-spread-asym-usfq-stop5_0fc203a` |

The muon range is the spread between three interaction models, not a confidence interval.

## Checks and limits

- The tracer agrees with OTSO within 0.08 GV in 33 directions, and with 60 points of the Smart & Shea 2015 vertical grid
  (Eastern Hemisphere) within 0.1 GV.
- Near Ecuador, only 3 of 9 published grid points agree within 0.1 GV. We found no published directional cutoff for Quito.
- MCEq is one-dimensional, and its low-energy hadronic uncertainty is not bounded here. There are no muon data yet.

## Install and run

```bash
python3.13 -m venv .venv && source .venv/bin/activate
pip install -e . pytest sympy geopack pyerfa MCEq==1.4.3 crflux globalsplinefit   # exact versions: env_freeze.txt
pytest -q               # fast suite
pytest -q -m slow       # tracing and convergence, about 2 h
python scripts/fig_poster.py
```

MCEq downloads its database on first use. The `otso_*.py` scripts need OTSO 1.3.15 in a separate environment.

## Layout

| Path | Content |
|---|---|
| `src/cutoff` | Störmer formula, field models, tracer, penumbra scan |
| `src/flux` | MCEq wrapper, directional flux, muon bending estimate |
| `src/provenance` | run manifests and figure metadata |
| `scripts`, `tests`, `config` | runs, figures, tests, sites and validation criteria |
| `refs`, `refs_pending` | reference values transcribed from the cited papers, with their source |
| `runs` | outputs; each folder has a `manifest.json` with command, versions and input hashes |
| `docs` | physical decisions (`NOTES.md`), sources (`references.md`), traceability rules (`rigor.md`); in Spanish |

This is an export of a private working repository. Commit hashes in run names and manifests refer to that repository,
local paths were shortened, and some files named in comments or notes are not included. The code was written with AI
assistance (Claude Code) under the direction of the first author ("JMN" in the notes).
