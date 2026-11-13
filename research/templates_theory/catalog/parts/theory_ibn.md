# Grillas teóricas para SNe Ibn (theory_ibn.csv)

Búsqueda del 2026-11-13 (agente template-scout, `kind=model_grid`). Las cifras salen de la página
abs de arXiv (API `export.arxiv.org`), de los metadatos de Zenodo (API `zenodo.org/api/records`) y
de los archivos listados dentro de cada tarball (por streaming, sin guardar el tarball).

## Fuentes registradas

| source_id | SED(t) | Descarga | Modelos | Comentario |
|---|---|---|---|---|
| `dessart22_ibn_cds_spectra` | no: solo espectros sin edad | Zenodo, CC BY 4.0 | 48 (+53 parciales) | La mejor fuente pública de espectros Ibn. No tiene eje temporal |
| `takei24_chips_hpoor` | no: solo bolométrica para Ibc | GitHub, GPL-3.0 | código | Genera curvas de Ibn/Icn a partir de progenitores MESA incluidos |
| `takei24_detached_csm_ibc` | no: bolométrica | no encontrada | sin cifra | Ibc interactuantes de subida lenta |

**Conclusión para Ibn:** no hay ninguna grilla pública con SED L_λ(t, λ). Lo más útil es combinar
dos cosas: los 48 espectros CMFGEN de Dessart+22, que dan la forma espectral (estado estacionario,
parametrizado por la potencia de choque), y curvas bolométricas generadas con CHIPS o con un modelo
analítico. Esa combinación ya es una SED construida por nosotros, no una grilla de los autores. Hay
que decirlo así en el informe.

## Búsquedas hechas

- WebSearch: "Type Ibn supernova model light curves helium-rich circumstellar interaction grid
  Maeda Moriya"; "Dessart Type Ibn supernova radiative transfer simulations helium-rich CSM
  interaction zenodo models"; "Takei Tsuna Shigeyama Type Ibn Icn light curve model CHIPS mass
  eruption".
- arXiv API: `cat:astro-ph.HE AND abs:Ibn AND abs:models` (40 resultados, la mayoría
  observacionales); `abs:"Type Ibn" AND abs:"grid"`; `abs:Ibn AND (abs:"radiative transfer" OR
  abs:"radiation hydrodynamics" OR abs:STELLA OR abs:SNEC OR abs:CMFGEN)`;
  `au:Dessart AND (abs:interaction OR abs:circumstellar)`; `abs:"ultra-stripped" AND abs:"light curves"`.
- Zenodo API: `title:"Type Ibn"` (encontró 8069692), `creators.name:"Dessart, Luc"` (32
  registros, revisados todos los títulos), `Ibn light curve`, `CHIPS supernova` (encontró los
  progenitores 10052341), `ultra-stripped supernova`, `creators.name:"Moriya, Takashi"`.
- GitHub API: README de DTsuna/CHIPS.

## Revisadas y no registradas (o sin datos)

- **Maeda & Moriya 2022** (arXiv:2201.00955, ApJ): modelo analítico de interacción con conversión
  de fotones de alta energía, aplicado a una muestra de Ibn. Da ecuaciones y parámetros ajustados,
  no una grilla publicada. Se podría reimplementar.
- **Pellegrino+22a** (arXiv:2110.15370): "grid of analytical model light curves" (CSM + 56Ni) para
  Ibn y transientes rápidos. No se encontró la grilla publicada. Es analítica y regenerable. No se
  registró aparte porque su versión para Icn (Pellegrino+22b) ya está en theory_icn.csv con el
  mismo método.
- **Moriya+25** (arXiv:2507.05506, PASJ): un solo modelo STELLA de SN ultra-stripped en CSM denso
  (eyecta 0.06 Msun, 9e49 erg) que se vería como Ibn. Un solo modelo y sin registro en Zenodo.
- **Wang+23** (arXiv:2305.05015, SN 2020nxt) y las series "Massive stars exploding in a He-rich
  CSM" X-XII: usan modelos adicionales de Dessart (comunicación privada, según la búsqueda). No son
  públicos.
- **Ercolino+24** (arXiv:2412.09893): modelos de evolución binaria (44 donantes) para el CSM de
  Ibn/Icn, sin curvas de luz ni espectros (el abstract dice que esos modelos "son necesarios").
- **Haynie+25** (arXiv:2503.08790): curvas de enfriamiento de choque de SN ultra-stripped
  comparadas con 2019kbj (Ibn). Es un subconjunto de modelos; no se revisó la disponibilidad.
- **Ni+26** (arXiv:2607.00453): código de ajuste analítico TransFit-CSM (GitHub CCNUastro/TransFit).
  Es un ajustador, no una grilla.
- **Wei+26** (arXiv:2608.26390): curvas bolométricas analíticas de SN ultra-stripped con CSM de
  binarias. No se revisó la disponibilidad.
- **Sawada+26** (arXiv:2604.12496): un ajuste STELLA a SN 2023uqf. Un solo objeto.
- **Khatami & Kasen 2024**: grilla genérica de interacción con opacidad gris. Se registró en
  theory_slsn_ii.csv (subclases SLSN-II;IIn;Ibn;Icn) para no duplicarla.
- **MOSFiT `csm`**: el catálogo observacional ya tiene `plasticc_sniin_mosfit` (839 SED de cuerpo
  negro). No es específica de Ibn y no se duplicó.

## Pendiente

- Pedir a L. Dessart las curvas HERACLES y los modelos posteriores a 2022 (Wang+23 y las series
  X-XII), que no están en Zenodo.
- Decidir si se corre CHIPS (progenitores de He de 15-29 Msun) para obtener una grilla bolométrica
  propia. El README dice que la multibanda para Ibc todavía no está disponible.
- El schema define `phase_range_d` respecto del pico. En los modelos el tiempo se mide desde la
  explosión o no existe, así que la columna se dejó vacía y el tiempo se anotó en `notes`. El
  validador no lo exige.
