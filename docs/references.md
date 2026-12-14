# references.md — fuentes citadas

Formato: clave · referencia · qué se usa · cómo se verificó (archivo local + página) · estado.
Estado `[NO VERIFICADO]` hasta que JMN lo cambie a `[VERIFICADO]`. PDFs en `literature/downloaded/` (hashes en `SHA256SUMS`;
los PDFs no se versionan). Pendientes de conseguir: `literature/downloaded/PAPERS_TO_REQUEST.txt`.

## Campo geomagnético
- **IGRF14-data** · IAGA (2024). IGRF-14. Zenodo. doi:10.5281/zenodo.14012302 · coeficientes de Gauss (vía `ppigrf/IGRF14.shc`) ·
  DOI tomado de la cabecera del .shc · [NO VERIFICADO]
- **Beggan2026** · Beggan, C.D., Kloss, C., Amblard, P., et al. International geomagnetic reference field: the fourteenth generation.
  *Earth, Planets and Space* 78:127 (2026). doi:10.1186/s40623-025-02360-0 · radio de referencia a = 6371.2 km, funciones de Legendre
  semi-normalizadas de Schmidt, estructura DGRF-2020 / IGRF-2025 / SV 2025–2030 · `Beggan2025_IGRF14_EPS.pdf`, p. 2 y p. 4 (texto extraído) · [NO VERIFICADO]

## Rigidez de corte: definiciones y método
- **Cooke1985** · Cooke, D.J., Humble, J.E., Shea, M.A., Smart, D.F., Lund, N., Rasmussen, I.L., Byrnak, B., Goret, P., Petrou, N.
  Re-evaluation of cosmic ray cutoff terminology. *19th ICRC* 5, 328–331, SH 6.1-11 (1985). NTRS 19850026771 ·
  definiciones de R_U, R_L y R_C (pp. 330–331); **ecuación de Störmer** (p. 330):
  R_S = M cos⁴λ / { r² [1 + (1 − cos³λ cosA sinZ)^{1/2}]² }, con "M … normalized value of 59.6 when r is expressed in units
  of earth radii" · `Cooke1985_…pdf` (escaneado; leído como imagen) · [NO VERIFICADO]
  → vertical (Z = 0): R_S = (M/4) cos⁴λ / r² = 14.9 cos⁴λ / r² GV con M = 59.6.
  → versión definitiva: **Cooke1991** (abajo).
- **SmartShea2019** · Smart, D.F., Shea, M.A. Vertical geomagnetic cutoff rigidities for epoch 2015. *PoS(ICRC2019)1154* ·
  método (p. 2): inicio vertical a 20 km sobre el elipsoide de referencia; paso de integración = 1 % de la distancia de giro; permitida si
  supera 25 radios terrestres; prohibida si reentra en la Tierra; ">200,000 Runge Kutta steps" sin solución → fallida, contada como prohibida;
  barrido descendente con intervalos de 0.01 GV; corte efectivo sumando las órbitas permitidas en la penumbra.
  **Tabla 1A/1B** (pp. 5–6): malla 5° × 15° de cortes efectivos verticales, IGRF-12, época 2015 · `SmartShea2019_…pdf` · [NO VERIFICADO]
- **SmartShea2000-NASA** · Smart, D.F., Shea, M.A. Geomagnetic Cutoff Rigidity Computer Program: Theory, Software Description and Example.
  Final Report, Grant NAG5-8009 (2000/2001). NTRS 20010071975 · RK de 4º orden (McCracken et al. 1962), paso ≈ 1 % del giro; radio de
  giro ρ[km] = 33.33 R[GV]/B[G]; definiciones R_U/R_L/R_C (p. ~7 del texto OCR) · `SmartShea_NASA-…pdf` (OCR) · [NO VERIFICADO]
- **Edmonds1987** · Edmonds, L. Boundary value problem for the solution of magnetic cutoff rigidities and some special applications.
  NASA-CR-180916 / JPL-PUB-87-9 (1987) · posible derivación del corte de Störmer (escaneado; sin revisar) · [NO VERIFICADO]

## Trazadores existentes
- **Larsen2023** · Larsen, N.P., Mishev, A., Usoskin, I. Development of a modern open source magnetospheric computation tool (OTSO).
  *PoS(ECRS)* 423, 142 (2023). doi:10.22323/1.423.0142 · chequeo cruzado opcional · [NO VERIFICADO]
- **Larsen2023JGR** · Larsen, N., Mishev, A., Usoskin, I. A New Open‐Source Geomagnetosphere Propagation Tool (OTSO) and Its Applications.
  *J. Geophys. Res. Space Phys.* 128(3), e2022JA031061 (2023; en línea 2023-02-24). doi:10.1029/2022JA031061 · CC BY 4.0 ·
  cita de OTSO 1.3.15, el código del chequeo cruzado de la fase 2b · [METADATOS VERIFICADOS] (Claude, 2026-12-01: registro de Crossref
  `api.crossref.org/works/10.1029/2022JA031061`, vía el agente web-fetch; coincide con el README de github.com/NLarsen15/OTSO).
  El texto del artículo **no** se leyó (la página del editor devolvió 403): nada de su contenido (integradores, pasos) se cita de él;
  lo que usamos de OTSO sale de su código y de su resumen impreso. PDF: sin descargar.

## Trabajos cercanos (novedad; ver literature/novelty.md)
- **SuarezDuran2018** · Asorey, H., Núñez, L.A., Suárez-Durán, M. Results from the LAGO space weather simulation chain. *Space Weather* 16 (2018).
  doi:10.1002/2017SW001774; arXiv:1802.08867 · MAGCOS, IGRF-11 + TSY01, 0.01 GV; Bucaramanga y Bariloche · [NO VERIFICADO]
- **SarmientoCano-ARTI** · Sarmiento-Cano, C., Suárez-Durán, M., …, Asorey, H. (LAGO). The ARTI framework: cosmic rays atmospheric background
  simulations. arXiv:2010.14591 (v2; publicado en *Eur. Phys. J. C*, referencia final por conseguir) · **Tabla 1: Quito (UIO), 2800 m,
  R_C = 12.2 GV** (época/modelo del corte no explícitos en v2) · `SarmientoCano_ARTI_…pdf`, verificado con pdftotext · [NO VERIFICADO]
- **Cordaro2019** · Cordaro, E.G., Venegas-Aravena, P., Laroze, D. *Adv. Space Res.* 63(7), 2290–2299 (2019). doi:10.1016/j.asr.2018.12.019 ·
  variación de R_c cerca de 70°W en 1975–2010 · solo metadatos · [NO VERIFICADO]

## Valores de referencia para validación (transcritos de imagen; re-verificados a 300 dpi por Claude el 2026-11-30, verificación delegada por JMN; fijados en `refs/smartshea2019_table1b_ecuador.csv`, sha256 0d5ce74dfcacef9129fb381680b8017c9e5112fc814e8f5fdc3348062782095f)
Smart & Shea 2019, Tabla 1B (p. impresa 6; época 2015, IGRF-12, corte efectivo vertical, GV; longitudes geográficas Este), filas que rodean Ecuador:

| lat \ lon E | 270 | 285 | 300 |
|---|---|---|---|
| 5  | 12.12 | 12.57 | 13.13 |
| 0  | 12.43 | 12.65 | 12.95 |
| −5 | 12.52 | 12.53 | 12.57 |

## Datos externos versionados
- **IGRF12-data** · coeficientes oficiales IGRF-12, `refs/igrf12/igrf12coeffs.txt`, descargados de
  https://www.ngdc.noaa.gov/IAGA/vmod/coeffs/igrf12coeffs.txt el 2026-11-30 (descarga autorizada por JMN; hecha con Python urllib).
  sha256 a0eaf7451641b4423ab21cd3128a52787e3748c7971d9d11dd45c259c63bedce. Paper: Thébault et al.,
  International Geomagnetic Reference Field: the 12th generation, Earth Planets Space 67 (2015), doi:10.1186/s40623-015-0228-9
  (DOI tal como aparece en la ref. [2] de SmartShea2019). Uso: reproducir la malla de Smart & Shea 2015 (fase 2b). [NO VERIFICADO]

## PDFs aportados por JMN (literature/pdfs/, 2026-11-29; hashes en literature/pdfs/SHA256SUMS; texto en literature/text/)
| Clave | Archivo | Texto extraído |
|---|---|---|
| Cooke1991 · Il Nuovo Cimento C 14, 213–234, doi:10.1007/BF02509357 | `bf02509357.pdf` | `Cooke1991_NuovoCimento.txt` |
| SmartSheaFluckiger2000 · Space Sci. Rev. 93, 305–333, doi:10.1023/A:1026556831199 | `smart2000.pdf` | `SmartSheaFluckiger2000_SSR.txt` |
| SmartShea2009 · Adv. Space Res. 44, 1107–1123, doi:10.1016/j.asr.2009.07.005 | `smart2009.pdf` | `SmartShea2009_ASR.txt` |
| SheaSmartMcCracken1965 · J. Geophys. Res. 70, 4117–4130, doi:10.1029/JZ070i017p04117 | `shea1965.pdf` | `SheaSmartMcCracken1965_JGR.txt` |
| Cordaro2019 · Adv. Space Res. 63, 2290–2299, doi:10.1016/j.asr.2018.12.019 | `cordaro2019.pdf` | `Cordaro2019_ASR.txt` |
| SarmientoCano2022 · Eur. Phys. J. C 82:1019, doi:10.1140/epjc/s10052-022-10883-z (Tabla 1, p. 9: UIO, Quito (0.20 S, 78.5 W), 2800 m, Rc = 12.2 GV/c, Ξ_All = 1260 m⁻² s⁻¹, GE_All = −12 %; IGRF13-2019 según su nota 3; sin penumbra) | `s10052-022-10883-z.pdf` | `SarmientoCano2022_EPJC_ARTI.txt` |
| Kruchinin2025 · Solar-Terrestrial Physics 11(2), 119–124, doi:10.12737/stp-112202512 | `5e84740b841d8bdb477a5426c03d4423.pdf` | `Kruchinin2025_STP.txt` |

- **Cooke1991, definición de corte efectivo** (p. 228, texto extraído): "Rc = Ru − Σ_{RL}^{Ru} ΔRi (allowed), where the trajectory
  calculations were performed at rigidity intervals ΔRi" (linear weighting). Es la fórmula que implementa la Task 7. [NO VERIFICADO]
- Pendiente (siguiente sesión, con `cite-verify`): confirmar el valor de Quito en la versión publicada de ARTI (2022); Kruchinin2025 revisado el 2026-11-30 (quinto trabajo de novelty.md; Tabla 1, pp. 120–121: R_eff 2025 IGRF-14 en monitores de neutrones, p. ej. PSNM 18.59 N 98.49 E → 16.70 GV; MXCO 19.33 N −99.18 E → 7.40 GV)
  (posibles cortes recientes con IGRF-13/14 como referencia adicional); revisar Cordaro2019 para novelty.md; Störmer en SmartSheaFluckiger2000.
- Sigue sin conseguirse: informe DTIC ADA126266 (no tiene DOI).

### Nevalainen2013 (PDF aportado por JMN el 2026-12-09; `literature/pdfs/nevalainen2013.pdf`, sha256 52fc1ff0ed0f1d5ff756f6e6144244003568571ed90063b3c229ec23d6c228da; texto en `literature/text/Nevalainen2013_ASR.txt`) [NO VERIFICADO por JMN]
- Nevalainen J., Usoskin I.G., Mishev A. (2013), Adv. Space Res. 52, 22–29, doi:10.1016/j.asr.2013.02.020 (volumen, páginas y DOI impresos en p. 22 y en Crossref).
- p. impresa 23: el IGRF truncado es "an approximation based on the centered aligned dipole and quadrupole"; p. 29: "the truncated IGRF (only dipole+quadrupole moments considered)". p. 23 (l. 94–96 del .txt): el dipolo excéntrico "also uses the first eight Gauss coefficients" (el "also" dice que el t-IGRF usa los mismos ocho). Ocho coeficientes son todos los de n ≤ 2 con todos los m (g10, g11, h11, g20, g21, h21, g22, h22), así que "aligned" no se lee como solo m = 0: es nuestro truncamiento en grado 2.
- p. 26: "effective vertical cutoff rigidity", "(20 km altitude)", trazado con PLANETOCOSMICS, campo externo Tsyganenko (1989) con "Kp = 0", época 2010 (pie de la Fig. 4, p. 28). "The results for the truncated IGRF model are essentially similar to those for the ED model and are not shown here".
- p. 26: la diferencia IGRF − dipolo excéntrico, "quantified as the standard deviation, is smaller than 1 GV"; "The only region with noticeable difference is the tropical Atlantic".
- p. 29: "within a few GV of the vertical cutoff rigidity".
- Fig. 4C (p. 28; **leída como imagen**, candidato): en Quito (0°, 78° O) el color es el verde del 0 GV de la escala (−4 a +4 GV). Solo vertical; ninguna dirección inclinada; sin muones.

## Fuentes de coordenadas de sitios (elegidos por Claude, delegado por JMN 2026-11-30; citas comprobadas con grep contra literature/text/sites_*.txt)
- **INAMHI2004** · Instituto Nacional de Meteorología e Hidrología (Ecuador), *Anuario Meteorológico 2004, Nro. 44* (Derechos reservados 2006),
  "Inventario de Estaciones Meteorológicas" · `literature/downloaded/sites/INAMHI_AnuarioMeteorologico_2004_Nro44.pdf`
  (sha256 61526d28…be29b; copia alojada en dpmmetals.com/site/assets/files/12825/am_2004.pdf, no en un dominio de INAMHI) ·
  M059 Tulcán Aeropuerto (PDF p. 193), M057 Riobamba Aeropuerto (p. 191), M067 Cuenca Aeropuerto (p. 183), M033 La Argelia-Loja (p. 186).
  El anuario 2011 (Nro. 51, `INAMHI_AnuarioMeteorologico_2011_Nro51.pdf`) repite La Argelia-Loja.
- **Ishitsuka2015** · Ishitsuka, J. (IGP), *Sun and Geosphere* 10(2):173–176 (2015), p. 173 · Observatorio de Huancayo: "12.00 south … 75.30 west …
  elevation of 3,350" · `literature/downloaded/sites/Ishitsuka2015_SunGeosphere_Huancayo.pdf` (sha256 en literature/downloaded/sites/SHA256SUMS)
- **SaavedraJones2001** · Saavedra, O., Jones, L.W., Nuovo Cim. C24:497–506 (2001), arXiv:astro-ph/0101554, p. 2 · laboratorio de Chacaltaya a 5220 m,
  "16◦ South Latitude. 291.8◦ East" · `literature/downloaded/sites/SaavedraJones2001_Chacaltaya_astro-ph0101554.pdf`
- Quito (UIO) y Chacaltaya (CHA): SarmientoCano2022, Tabla 1, p. 9 (ya en la tabla de PDFs de JMN).
- Otras fuentes encontradas, no usadas: AIP de la DGAC de Ecuador (ARP de SETU 2941 m, SERB 2789 m, SECU 2532 m; página web, no copiada localmente),
  ISGI (HUA −12.041, 284.679 E, 3313 m), Moreno et al. 2024 ACP (GAW de Chacaltaya, 5240 m).

## Fase 3: flujo de muones (añadido 2026-12-02 por Claude; metadatos comprobados en arXiv, INSPIRE o la página de citas de MCEq)
- **Sanuki2002** · Sanuki, T., Fujikawa, M., Abe, K., et al. (BESS), "Measurements of atmospheric muon spectra at mountain altitude", Phys. Lett. B 541 (2002) 234–242; Erratum B 581 (2004) 272–273; arXiv:astro-ph/0205427v3 (29 Nov 2003; "Mean momentum in Table 1 was corrected"); doi:10.1016/S0370-2693(02)02265-7 · `literature/downloaded/Sanuki2002_BESS_Norikura_astro-ph0205427v3.pdf` · p. 3: Norikura "36◦ 06′ N, 137◦ 33′ E … 2,770 m above sea level. The vertical geomagnetic cutoff rigidity is 11.2 GV"; "742.4 (2.9) g/cm2"; p. 4: "cos θz ≥ 0.98"; Tabla 1 (pp. 20–21) → `refs_pending/sanuki2002_norikura_table1.csv`. [Tabla re-leída contra la imagen por Claude; NO VERIFICADO por JMN]
- **Motoki2003** · Motoki, M., Sanuki, T., Orito, S., et al. (BESS), "Precise Measurements of Atmospheric Muon Fluxes with the BESS Spectrometer", Astropart. Phys. 19 (2003) 113–126; arXiv:astro-ph/0205344v1; doi:10.1016/S0927-6505(02)00195-0 · `literature/downloaded/Motoki2003_BESS_Tsukuba_astro-ph0205344.pdf` · p. 7: "KEK is located at 30 m above sea level. The vertical cutoff rigidity is 11.4 GV"; "1010 hPa (1030 g/cm2 )"; p. 8: "cos θ ≥ 0.98", "cos θ = 0.990 for Tsukuba"; Tabla 1 (pp. 28–31) → `refs_pending/motoki2003_tsukuba_table1.csv`. [NO VERIFICADO por JMN]
- **MCEq** · Fedynitch, A., Engel, R., Gaisser, T. K., Riehn, F., Stanev, T., "Calculation of conventional and prompt lepton fluxes at very high energy", EPJ Web Conf. 99 (2015) 08001, arXiv:1503.00544 (cita pedida por https://mceq.readthedocs.io/en/latest/citeus.html); y Fedynitch, Riehn, Engel, Gaisser, Stanev, "Hadronic interaction model sibyll 2.3c and inclusive lepton fluxes", Phys. Rev. D 100 (2019) 103018, arXiv:1806.04140.
- **GSF2026** · Fedynitch, A., Fujisue, K., Dembinski, H., Engel, R., "Global Spline Fit: A unified data-driven view of the cosmic-ray spectrum and mass composition from GeV to the highest energies", arXiv:2609.32649 (26 Sep 2026; sin revista). Modulación solar (serie φ de la versión 2026.1): Ghelfi, A., Maurin, D., Cheminet, A., Derome, L., Hubert, G., Melot, F., "Neutron monitors and muon detectors for solar modulation studies: 2. ϕ time series", Adv. Space Res. 60 (2017) 833–847, doi:10.1016/j.asr.2016.06.027 (INSPIRE 1474379; arXiv:1607.01976 según el resumen del agente, no verbatim). Serie alternativa del paquete: Usoskin, Gil, Kovaltsov, Mishev, Mikhailov, J. Geophys. Res. Space Phys. 122 (2017) 3875–3887, doi:10.1002/2016JA023819, arXiv:1705.07197 (INSPIRE 1600902).
- **Gaisser2012** · Gaisser, T. K., "Spectrum of cosmic-ray nucleons, kaon production, and the atmospheric muon charge ratio", Astropart. Phys. 35 (2012) 801–806, doi:10.1016/j.astropartphys.2012.02.010, arXiv:1111.6675 (INSPIRE). Modelo H3a.
- **Riehn2020** · Riehn, F., Engel, R., Fedynitch, A., Gaisser, T. K., Stanev, T., "Hadronic interaction model Sibyll 2.3d and extensive air showers", Phys. Rev. D 102 (2020) 063002, doi:10.1103/PhysRevD.102.063002, arXiv:1912.03300 (INSPIRE).
- Modelos de sensibilidad (cita según la página de MCEq): DPMJET-III (Roesler, Engel, Ranft, MC2000; versión 19.3: Fedynitch, CERN-THESIS-2015-371); EPOS-LHC (Pierog et al., Phys. Rev. C 92 (2015) 034906, arXiv:1306.0121); QGSJET-II-04 (Ostapchenko, Phys. Rev. D 83 (2011) 014018); atmósfera CORSIKA (Heck et al., FZKA 6019, 1998); NRLMSISE-00 (Picone et al., JGR 107(A12) 1468, 2002, doi:10.1029/2002JA009430).
- **Pethuraj2026** · Pethuraj, S., Shah, R., Majumder, G., John, J. M., "Charge-dependent atmospheric muon flux at 17 GV geomagnetic cutoff with the mini-ICAL detector", arXiv:2607.23330v2 (22 Sep 2026; sin revista) · `literature/downloaded/Pethuraj2026_miniICAL_17GV_arXiv2607.23330v2.pdf` · resumen: "IICHEP Transit Campus, Madurai (altitude 150 m; …; vertical cutoff rigidity 17 GV)"; p. 4: datos del 12 al 28 de diciembre de 2018; Tablas 1–2 del apéndice (pp. 24–25 impresas) → `refs_pending/pethuraj2026_miniical_tables.csv` (columna cos θ′ > 0.98; Tabla 2 cotejada con la imagen). Uso: **comparación**, no compuerta. [NO VERIFICADO por JMN]

## Fase 2c: campo externo (añadido 2026-12-03 por Claude; búsqueda de un subagente, citas comprobadas con grep contra literature/text/)
- **SmartShea1999-SH3.6.28** · Smart, D.F., Shea, M.A., Flückiger, E.O. "Calculated Vertical Cutoff Rigidities for the International Space Station During Magnetically Quiet Times", Proc. 26th ICRC (Salt Lake City, 1999), paper SH 3.6.28 (sin números de página en el PDF; volumen no impreso en el PDF) · `literature/downloaded/SmartSheaFluckiger1999_ICRC26_SH3.6.28_T89-cutoff-grid-450km-Kp0-Kp2.pdf` · Método: "initiated in the vertical direction from a distance of 6821.2 km from the geocenter, (450 km altitude above the average earth radius of 6371.2 km)"; "any trajectory path that came lower than this distance [20 km above the international reference ellipsoid] was considered to be re-entrant"; "'vertical' is the direction radial from the earth center"; Tsyganenko (1989) + IGRF 1995.0 (Sabaka et al., 1997); "Rigidity intervals of 0.01 GV"; R_C por suma de permitidas (Shea et al. 1965); "for an internal magnetic field epoch of 1 January 1995, are the average of cutoff calculations for 00, 06, 12 and 18 UT". Tabla 1 (Kp = 0) y Tabla 2 (Kp = 2), R_C efectivo vertical a 450 km. Uso: compuerta publicada de la 2c (`refs_pending/smartshea1999_t89_450km_andes.csv`). [citas comprobadas por Claude; NO VERIFICADO por JMN]
- **SmartShea1999-SH3.6.29** · Smart, D.F., Shea, M.A., Flückiger, E.O., Tylka, A.J., Boberg, P.R. "Calculated Vertical Cutoff Rigidities for the International Space Station During Magnetically Active Times", Proc. 26th ICRC (1999), paper SH 3.6.29 · `literature/downloaded/SmartShea1999_ICRC26_SH3.6.29_T89-cutoff-grid-450km-Kp5-Dst300.pdf` · mismo método; "The Boberg et al. (1995) extension was used to describe the magnetospheric fields for magnetic activity levels exceeding Kp values of 5"; Tabla 1 (Kp = 5) y Tabla 2 (Kp = 5, Dst = −300). [citas comprobadas por Claude; NO VERIFICADO por JMN]
- **SmartShea1999-SH3.6.08** · Smart, Shea, Flückiger, Tylka, Boberg, Proc. 26th ICRC (1999), paper SH 3.6.08 (cambio del corte con Kp y Dst; solo figuras) · `literature/downloaded/SmartShea1999_ICRC26_SH3.6.08_cutoff-change-vs-Kp-Dst.pdf`. No usado para valores.
- **Tsyganenko1989 (T89c)** · Tsyganenko, N.A., Planet. Space Sci. 37, 5 (1989), tal como lo cita el docstring de `geopack.t89` (geopack 1.0.13, S. Tian; versión T89c del 1996-02-12). Artículo no leído. [NO VERIFICADO]
- **geopack** · geopack 1.0.13 (PyPI; https://github.com/tsssss/geopack, metadatos de `pip show`). Solo se usa el módulo `geopack.t89`.
- **ERFA** · pyerfa 2.0.1.5 (envoltura de ERFA, derivada de IAU SOFA). Posición del Sol (`epv00`) y matriz celeste→terrestre (`c2t06a`).

## Incertidumbre de modelo del flujo de muones (añadido 2026-12-03; citas comprobadas con grep)
- **YanezFedynitch2023** · Yañez, J.P., Fedynitch, A. "daemonflux: DAta-drivEn MuOn-calibrated atmospheric Neutrino Flux", Phys. Rev. D 107, 123037 (2023), arXiv:2303.00022v3 (DOI según el subagente, no visto en el PDF: 10.1103/PhysRevD.107.123037) · `literature/downloaded/YanezFedynitch2023_daemonflux-muon-calibrated-flux-uncertainty_arXiv2303.00022v3.pdf` · p. PDF 15: "The uncertainties in the fluxes and ratios of muons are under 10% up to energies of 10 TeV."; p. PDF 2: "the relevant range for this work is ∼ 5−10 000 GeV, motivated by the availability of surface muon flux data". Por debajo de ~5 GeV no da cifra. [NO VERIFICADO por JMN]
- **FedynitchHuber2022** · Fedynitch, A., Huber, M. "Data-driven hadronic interaction model for atmospheric lepton flux calculations", Phys. Rev. D 106, 083018 (2022), arXiv:2205.14766v2 · `literature/downloaded/FedynitchHuber2022_DDM-data-driven-hadronic-model_arXiv2205.14766v2.pdf`. Contexto, sin cifra directa para 1–100 GeV.

## Asimetría este–oeste y direcciones candidatas (añadido 2026-12-03 por Claude; búsqueda de dos subagentes; citas comprobadas con grep contra `literature/text/` salvo donde se indica) [NO VERIFICADO por JMN]
- **Pethuraj2020** · Pethuraj, S., Majumder, G., Datar, V.M., Mondal, N.K., Ravindran, K.C., Satyanarayana, B., "Measurement of azimuthal dependent muon flux by 2 m × 2 m RPC stack at IICHEP-Madurai", Exp. Astron. 49, 141–157 (2020), arXiv:1905.00739v2 · `literature/downloaded/Pethuraj2020_EW-asymmetry-Madurai_arXiv1905.00739.pdf` · Madurai, 160 m; ajuste "f(φ) = P0(1 + A sin(−φ + φ0))" (ec. 5, p. 14); "an energy threshold of 38 GeV (12 GeV) is experienced by the primaries entering the atmosphere at 60◦ zenith angle and are coming from the east (west) direction" (p. 15). Fig. 10a (p. 14), **leída de la figura por Claude**: A de datos ≈ 3.5–4 % en cos θ ≈ 0.97 hasta ≈ 12–13 % en cos θ ≈ 0.5–0.6.
- **Navia2004 (TUPI)** · Navia, C.E., Augusto, C.R.A., Robba, M.B., Malheiro, M., Shigueoka, H., arXiv:astro-ph/0411707 · `literature/downloaded/Navia2004_TUPI-WE-asymmetry_astro-ph0411707.pdf` · Niterói, nivel del mar; "the W-E asymmetry is defined as the ratio [(W − E)/(W + E)]"; Tabla 1: TUPI E–O θ = 20°, 9.8 GV, > 0.3 GeV: "(18 ± 3)%"; Okayama (Tokiwa et al. 2003, 28th ICRC, de segunda mano) θ = 20°, 12 GV, 1−3 GeV: "(17 ± 4)%". Advertencia del propio texto (p. 3): "in the directions South and West there are two walls with a thickness close to 165 g/cm2".
- **AguilarRivera2025** · PoS(ICRC2025)1260, doi:10.22323/1.501.1260 · `literature/downloaded/AguilarRivera2025_ICRC_EW-RPC-Puebla_PoS501-1260.pdf` · Puebla, 2100 m, RPC compacto; atribuyen los valores grandes a "a window and walls effects of the building" (p. 5).
- **Riggi2020** · PoS(EPS-HEP2019)038 · `literature/downloaded/Riggi2020_EPSHEP_MEV-Etna_PoS364-038.pdf` · Etna, ~3100 m; "asymmetry factors up to 18% were observed for large zenithal angles" (p. 4).
- **Axani2025 (v3X)** · arXiv:2508.12111 · BMP280 de presión y temperatura; tasas de coincidencia en un sótano. **Solo por el resumen del subagente (fetch); NO VERIFICADO.**
- **Mitrica2010** · arXiv:1010.1544 · `literature/downloaded/Mitrica2010_WILLI-EW_arXiv1010.1544.pdf` · Bucarest, 5.6 GV; mecanismo de carga y recorrido de los muones: "different charges have different path lengths … This influence leads to the latitude effects of the flux and to the so-called East West effect" (sec. 4).
- **PDG2020-CR** · Beatty, Matthews, Wakely, "30. Cosmic Rays", en P.A. Zyla et al. (Particle Data Group), Prog. Theor. Exp. Phys. 2020, 083C01 (impreso en el PDF). Bajado con web-fetch el 2026-12-09 (`literature/downloaded/PDG2020_rev-cosmic-rays.pdf`, sha256 69b5c25c…). p. 7 (PDF), Sect. 30.3.1: "Most muons are produced high in the atmosphere (typically 15 km) and lose about 2 GeV to ionization before reaching the ground." La edición 2024 ya no trae esa frase. Es un valor típico, no una distribución.
- **Lipari2000** · Astropart. Phys. 14, 171 (2000), hep-ph/0003013 · "The east–west effect for atmospheric neutrinos" (título impreso en el PDF de arXiv v1, bajado con web-fetch el 2026-12-09: `literature/downloaded/Lipari2000_eastwest_hep-ph0003013.pdf`, sha256 d7b7cff5…; texto en `literature/text/`). p. 6, ec. (6): dp_z/dt = +q β_east |B_hor|; "Positively charged particles (q > 0) traveling east (βy < 0) have dpz /dt > 0, and are bent up". p. 7: los piones se curvan mucho menos que los muones (vida media dos órdenes menor). Es sobre neutrinos en Kamioka: da el mecanismo y el signo, **no** un tamaño del efecto en muones a nivel del suelo.
- **Diep2004** · Nucl. Phys. B 678, 3 (2004), doi:10.1016/j.nuclphysb.2003.11.035 · E–O en Hanoi (~17 GV) con telescopio de centelleadores. **Solo resumen (INSPIRE); valores NO VERIFICADOS.**
- **Duldig2001** · PASA, astro-ph/0010147 · histórico: "15% (total intensity) to 30% (hard component) at 45o zenith angle with the maximum response arriving from the west" (sec. 2).
- **Vargas2015 (LAGO Ecuador)** · PoS(ICRC2015)135 · `literature/downloaded/Vargas2015_ICRC_LAGO-Ecuador_PoS236-135.pdf` · "two in the city of Quito, USFQ (2430 m.a.s.l) and EPN (2830 m.a.s.l)"; detector "Panchito" en "the valley of Cumbaya". Sin cortes ni datos de USFQ.
- **Sidelnik2015 (sitios LAGO)** · PoS(ICRC2015)665 · `literature/downloaded/Sidelnik2015_ICRC_LAGO-sites_PoS236-665.pdf` · Tabla 1: "Quito-SF 1 2800 12.49 0.2 S 78.5 W" (R_C vertical, GV).
- **Asorey2015 (LAGO direccional)** · PoS(ICRC2015)142 · `literature/downloaded/Asorey2015_ICRC_LAGO-directional-geomag_PoS236-142.pdf` · cortes direccionales para Bucaramanga (no Ecuador).
- **CazarRamirez2023** · Avances en Ciencias e Ingenierías 15(2) e3130, doi:10.18272/aci.v15i2.3130 · `literature/downloaded/CazarRamirez2023_ACI_LAGO-GRB-DAQ-Panchito.pdf` · DAQ probado en "Panchito … a 2300 msnm" (p. 12); prueba de DAQ, no medición física.
- **Mubashir2023** · JGR Space Physics 128, e2023JA031943, doi:10.1029/2023JA031943 · `literature/downloaded/Mubashir2023_JGR_lowcost-detectors-space-weather.pdf` · detectores de bajo costo cerca del ecuador: "about 100 counts per minute", "statistical precision of the hourly count is about 1.3%"; "β values … −0.2%/mb and −0.06%/mb".
- **Qirko (QuarkNet, mayo 2024)** · PDF de AIP sin DOI visto · `literature/downloaded/Qirko_QuarkNet-Forbush-May2024.pdf` · "Detectors with low flux measured a statistically insignificant decrease at CME onset". Revista NO VERIFICADA.
- **Mendonca2019** · JGR Space Physics, doi:10.1029/2019JA026651, arXiv:1910.06187 · `literature/downloaded/Mendonca2019_JGR_GMDN-barometric_arXiv1910.06187.pdf` · "barometric coefficients are between -0.15 and -0.10 %/hPa on NGY, KWT and SMS".
- **GRAPES-3 2026** · Paul, Arunbabu et al., arXiv:2602.11847 · "pressure coefficient (β) = –0.128 %hPa⁻¹", Ooty 2200 m. **Sustituida por la entrada Paul2026 (GRAPES-3) de la sección siguiente, con la cita leída localmente; se conserva como historial.**
- **Briki2023** · JCAP 04 (2023) 025, arXiv:2206.13061 · `literature/downloaded/Briki2023_JCAP_zenith-exponent_arXiv2206.13061.pdf` · Tabla 3: Pethuraj 17.6 GV, 160 m, n = 2.00±0.16; Pal 16 GV, n = 2.15±0.01; Riggi 8 GV, 3100 m, n = 1.83±0.13; "the dependence of n on the cutoff rigidity Pc is not yet very clear" (p. 9).

## Sistemáticos de la medición, dipolo excéntrico y SAA (añadido 2026-12-08 por Claude; descargas con web-fetch; citas leídas por Claude en `literature/text/`) [NO VERIFICADO por JMN]
- **Beggan2026, posición de la SAA** (ya estaba en local) · p. impresa 13 ("Page 13 of 20"): "The minimum total field value at 2025.0 on the Earth's surface is 22,071 nT and lies at 26.22◦S, 60.03◦W in a rural area of northeastern Argentina." Cierra el NEEDS_REFERENCE de la SAA.
- **LaundalRichmond2017** · Laundal, K.M., Richmond, A.D. Magnetic Coordinate Systems. *Space Sci. Rev.*, doi:10.1007/s11214-016-0275-y; arXiv:1611.10321 · `literature/downloaded/LaundalRichmond2017_SSR_magnetic-coordinates_arXiv1611.10321.pdf` · sección 3.3, ecs. (23)–(32): posición del dipolo excéntrico de Schmidt a partir de los ocho primeros coeficientes de Gauss; "has the same magnitude and orientation as that of the centered dipole"; chequeo numérico, ec. (33): δ ≈ 576.8 km con IGRF-12, 2015. Cierra el NEEDS_REFERENCE de las fórmulas del dipolo excéntrico. **Implementado el 2026-12-09 (`cutoff.field.EccentricDipoleField`, validado contra δ = 576.8 km y los polos publicados; NOTES.md 2026-12-09).**
- **SchindeleggerRay2014** · Schindelegger, M., Ray, R.D. Surface Pressure Tide Climatologies Deduced from a Quality-Controlled Network of Barometric Observations. *Mon. Wea. Rev.* 142, 4872–4889 (páginas y volumen de la cabecera y los metadatos del PDF) · `literature/downloaded/SchindeleggerRay2014_MWR_pressure-tides.pdf` · introducción: S2 "peaking usually 2–3 h before noon (and midnight) with amplitudes that exceed 120 Pa in the tropics"; "Local wind and temperature variation may accentuate S1 beyond 180 Pa". Cierra el NEEDS_REFERENCE de la marea barométrica. Nuestro barómetro dio 1.2–1.4 hPa y máximos a las ~9.5 y ~21.5 h (LOG.md 2026-12-04).
- **Mendonca2019** (ya registrada) · coeficiente barométrico de muones: "around -0.16 and -0.15 %/hPa" (Hobart) y "between -0.15 and -0.10 %/hPa on NGY, KWT and SMS".
- **Paul2026 (GRAPES-3)** · Paul, S., Arunbabu, K.P., et al. Monitoring the upper atmospheric temperature and interplanetary magnetic field with the GRAPES-3 muon telescope. arXiv:2602.11847v2 · `literature/downloaded/Paul2026_GRAPES3-muon-temperature_arXiv2602.11847v2.pdf` · sección 3: "The pressure effect on muon flux is corrected using a pressure coefficient (β) = –0.128 %hPa−1 [24]". Sustituye la entrada "GRAPES-3 2026 … NO VERIFICADO localmente".
- **Munakata2015** · Munakata, K., et al. North-south anisotropy of galactic cosmic rays observed with the Global Muon Detector Network (GMDN). PoS(ICRC2015)056 · `literature/downloaded/Munakata2015_ICRC_NS-anisotropy-GMDN_PoS236-056.pdf` · la anisotropía N–S (heliosférica) invierte su signo con el sector del campo interplanetario ("toward" positiva, "away" negativa "in most rotations"). **El texto no da la amplitud en números; solo las figuras 1 y 2** (los ejes llegan a ±0.4 % y ±0.5 %): no se usa como valor.
- **Duldig2001** (ya registrada) · anisotropía diurna solar, modelo sin derivas: "the anisotropy should have an amplitude of 0.6%" (sec. 5.5, espacio libre, no en la superficie).
