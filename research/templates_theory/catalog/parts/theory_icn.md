# Grillas teóricas para SNe Icn (theory_icn.csv)

Búsqueda del 2026-11-13 (agente template-scout, `kind=model_grid`).

## Fuentes registradas

| source_id | SED(t) | Descarga | Modelos | Comentario |
|---|---|---|---|---|
| `wu24_onecowd_icn_stella` | sí, STELLA de baja resolución (.ph) + UBVRI (.tt) | Zenodo, CC BY 4.0, zip de 436 MB | 17 | Solo el canal de fusión ONe+CO WD (ajusta 2019jc) |
| `pellegrino22_icn_analytic` | no, bolométrica analítica | no publicada | n/a | Regenerable con las ecuaciones del paper |

`takei24_chips_hpoor` (en theory_ibn.csv) también sirve para Icn: trae 4 progenitores pobres en H
y en He (20, 22, 25 y 29 Msun), pero solo da curvas bolométricas. `khatami_kasen24_csm_landscape`
(en theory_slsn_ii.csv) es genérica y tampoco es pública.

**Conclusión para Icn:** la única grilla pública con SED dependiente del tiempo es la de Wu+24: 17
modelos STELLA, con SED en unos 40 bins de frecuencia y magnitudes UBVRI. Representa un solo canal
de progenitor (fusión de enanas blancas). **No hay ninguna grilla pública de explosiones de
Wolf-Rayet en CSM rico en C/O con transporte radiativo no-LTE.** Para una clase de Icn general,
la grilla de Wu+24 queda corta.

## Búsquedas hechas

- WebSearch: "Type Icn supernova radiative transfer models grid spectra light curves Wolf-Rayet CSM
  interaction"; "Dessart Hillier Kuncarayakti 2022 Type Icn supernovae spectral modeling interaction
  CMFGEN" (no existe un paper de Dessart sobre Icn: el de 2022 es sobre Ibn).
- arXiv API: `cat:astro-ph.HE AND ti:Icn` (17 resultados, revisados todos);
  `abs:Icn AND (abs:"radiative transfer" OR abs:"radiation hydrodynamics" OR abs:CMFGEN OR
  abs:STELLA OR abs:SNEC)` (0 resultados); `abs:"Icn" AND abs:"grid"`.
- Zenodo API: `Type Icn` (sin resultados útiles), `interacting supernova light curve grid`
  (encontró 11066927).
- Zip de Wu+24 listado por rangos HTTP (515 entradas: 17 .tt, 34 .ph, 20 .lbol). Se leyeron el
  encabezado de un .tt y las primeras líneas de un .ph, sin descargar el zip.

## Revisadas y no registradas

- **Nagao+23** (arXiv:2303.07721, SN 2021ckj): espectros TARDIS ajustados a un objeto, con
  luminosidad aumentada a mano porque TARDIS no trata la interacción. No es una grilla.
- **Perley+22** (arXiv:2111.12110, SN 2021csp), **Davis+23** (arXiv:2211.05134, SN 2022ann),
  **Gangopadhyay+25** (2023xgo), **Hu+26**, **Shi+26** y **Aster+26** (2024abvb), **Das+26** (2018erx):
  son observacionales, con ajustes de un objeto.
- **Metzger 2022** (arXiv:2203.04331): modelo analítico de fusiones WR/agujero negro. Sin grilla.
- **Inoue+24** (arXiv:2412.09066): emisión en rayos X. No sirve para el óptico.
- **Ercolino+24**: progenitores, sin curvas de luz (ver theory_ibn.md).

## Pendiente

- Preguntar en la literatura reciente (o a los autores de Pellegrino+22 y Perley+22) por modelos
  CMFGEN de Icn. En las búsquedas no apareció ninguno público.
- Si se usa Wu+24, convertir los `.ph` de STELLA a L_λ(t) y verificar la resolución espectral
  real antes del NMF.
