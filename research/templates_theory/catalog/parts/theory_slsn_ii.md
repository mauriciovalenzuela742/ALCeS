# Grillas teóricas para SLSN-II (theory_slsn_ii.csv)

Búsqueda del 2026-11-13 (agente template-scout, `kind=model_grid`).

## Fuentes registradas

| source_id | SED(t) | Descarga | Modelos | Mecanismo |
|---|---|---|---|---|
| `dessart15_slsn_iin_models` | espectros de 1 modelo (9 épocas, 20.8-208.3 d) + 8 modelos de radiación-hidrodinámica | Zenodo, CC BY 4.0 | 8 | CSM rico en H (tipo 2010jl) |
| `dessart18_iptf14hls_magnetar` | **sí**: 69 espectros de 1.2 a 600 d, 1000-25100 Å | Zenodo, CC BY 4.0 | 1 | Magnetar en eyecta de SN II |
| `dessart_audit18_slsn_ii_magnetar` | bolométrica + espectros | no encontrada | sin cifra (3 B × 3 E_rot) | Magnetar en BSG/RSG |
| `wagle24_superlite_csm` | espectros SuperLite | a pedir | 45 | CSM rico en H (y en He) |
| `khatami_kasen24_csm_landscape` | no, bolométrica gris | no encontrada | unos 100 | CSM genérico |
| `hiramatsu26_ia_csm_stella` | no, curvas ópticas | no encontrada | 32 configuraciones de CSM × 4 Ia | Ia-CSM |
| `orellana18_h_rich_magnetar` | no, bolométrica | no encontrada | sin cifra | Magnetar en RSG |

**Conclusión para SLSN-II:** no hay una grilla pública con SED(t) y varios modelos. Lo público son
dos series espectrales de un modelo cada una (Dessart 2018, magnetar, 1-600 d; Dessart+15, CSM, 9
épocas), más 8 modelos de radiación-hidrodinámica de Dessart+15 con un formato (`energy.dat`) que
el registro no documenta. Con eso no alcanza para un NMF con variación de parámetros. Las grillas
con variación real (Dessart & Audit 2018, Wagle+24, Khatami & Kasen 2024) no están publicadas.
Wagle+24 es la más prometedora para pedir: 45 modelos con espectros y código público.

## Búsquedas hechas

- arXiv API: `abs:"SLSN-II"`; `abs:"superluminous" AND abs:"Type II" AND abs:models`;
  `abs:"superluminous" AND abs:"interacting" AND abs:"grid"`; `abs:"superluminous" AND
  abs:"hydrogen-rich" AND (abs:"radiation hydrodynamics" OR abs:STELLA OR abs:"radiative transfer")`;
  `au:Dessart AND au:Audit`; `au:Dessart AND abs:magnetar`; `au:Moriya AND abs:circumstellar AND
  (abs:grid OR abs:"light-curve models")`.
- WebSearch: "Khatami Kasen landscape thermal transients circumstellar interaction grid light
  curves arXiv".
- Zenodo API: `superluminous type II`, `superluminous hydrogen-rich model`,
  `title:"super-luminous"`, `title:"powered by magnetars"` (solo encontró la versión Ic,
  5525011), `creators.name:"Dessart, Luc"`, `Khatami` (nada), `SuperLite` (solo el código,
  8111119).
- Se leyeron los textos HTML de arXiv de Khatami & Kasen (completo), Wagle+24 e Hiramatsu+26
  (completo) buscando declaraciones de disponibilidad, y las páginas 1-4 del PDF de Orellana+18.

## Revisadas y no registradas

- **Vlasis+16** (arXiv:1602.05864): radiación-hidrodinámica 2D de SLSN IIn asimétricas. No se
  encontró registro en Zenodo.
- **Dessart+16** (arXiv:1602.02977) y **SN 1994W** (Zenodo 5510362): IIn de luminosidad normal, no
  SLSN.
- **Dessart & Hillier 2022** (Zenodo 7970421) y **Dessart & Jacobson-Galán 2023** (Zenodo 15788882):
  SN II con CSM, públicas, pero de luminosidad de SN II normal. Pueden servir de comparación para
  IIn/II.
- **Suzuki+21** (arXiv:2012.13283, SN 2016aps): ajuste de radiación-hidrodinámica a un objeto, más
  relaciones analíticas. No es una grilla publicada.
- **Moriya+13** (arXiv:1204.6109, SN 2006gy): modelo de un objeto.
- **PLAsTiCC SNIIn-MOSFIT** (`plasticc_sniin_mosfit`, ya está en el catálogo observacional): 839 SED
  de cuerpo negro del modelo `csm` de MOSFiT. Un subconjunto de alta luminosidad podría servir
  como sustituto de SLSN-II, pero no se duplicó ni se verificó aquí.
- **Kangas+25/26, Pessi+25 (Zenodo 14711673), Hu+26**: son observacionales.

## Pendiente

- Pedir a Wagle/Chatzopoulos los 45 modelos SuperLite, o correr SuperLite (código público,
  GPL-3.0).
- Pedir a Dessart los modelos de Dessart & Audit 2018 y aclarar el formato de `energy.dat`
  (Dessart+15).
- Confirmar el número de modelos de Dessart & Audit 2018 (en el abstract son 3 valores de B y 3
  de E_rot, pero no está dicho que se corrieran todas las combinaciones).
