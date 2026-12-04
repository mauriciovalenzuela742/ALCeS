# Censo de SN Ic-BL públicas (2026-12-03)

`build_icbl_census.py` (librería estándar, caché de 162 MB en `objects/raw/icbl_census/`) escribe `icbl_census.csv`.
Con `--offline` repite el resultado solo con la caché (mismo md5 que la corrida con red).

**Total 327**: 142 en la muestra (96 ZTF, 34 (i)PTF, 10 CfA, 2 CSP) y 185 nuevas (142 firmes, 43 dudosas). 30 de las
nuevas tienen GRB/XRF/EP. 10 nuevas ya estaban en `merged.csv` sin estar en el entrenamiento. 12 no tienen nombre IAU ni
ZTF y 1 no tiene posición. **26 cumplen el criterio mecánico de usable** y otras 7 solo fallan por el z.

## Criterios

- Unión por nombre y alias (también los de Rochester y BTS) y por posición ≤2". No quedan pares sin unir a 2–15".
- `class_conf=dudosa` si una fuente duda o contradice ("?", "/", SLSN, FBOT, IIn), o si BTS, TNS o Rochester dan otro tipo.
  Los tipos genéricos viejos de Rochester ("Ic", "Ib/c", "Ib") no cuentan si un paper dice Ic-BL; queda en `notes`.
- `USABLE`: nueva, firme, z con ≥3 decimales, ≥15 detecciones y ≥2 puntos pre-máximo. ZTF: detecciones positivas de ALeRCE
  en [−30,+200] d del descubrimiento. OSC: JSON, ópticas en [−40,+150] d del pico. El máximo es el punto más brillante, sin ajuste.
- **≥3 decimales no prueba que z sea del host.** `z_quality=host_lines` exige z de host de paper, de NED con zflag S*, del
  host de Rochester (cerca del z de BTS/TNS/papers) o de OSC con `kind=host`; en estos dos no se verificó que sean líneas. Si el
  host de Rochester u OSC queda lejos del z de la SN, no se elige (queda en `notes` como discrepante).
- Los ceros finales de z se recortan (TNS 0.120 queda 0.12), así que `z_decimals` es un mínimo.
- `alerce_bands` cuenta la ventana de la SN; `alerce_ndet`, `first` y `last` son del oid completo.

## Fuentes (Ic-BL encontradas / nuevas)

WISeREP 236/118 (metadatos ya en caché local, sin key); OSC 236/119 (`catalog.min.json` de sne.space); Rochester 205/105;
Fink ZTF, clase TNS 110/35; ZTF BTS 106/13; Finneran+25 (2411.11503) 74/41; SOUSA 55/19; Srinivasaragavan+24 36/2;
GRBSN webtool 28/24; Dong+25 (SN-GRB, GitHub) 25/22; Modjaz+16 23/12; Shivvers+19 23/12; Anand+24 17/3 (18 filas; GRB 190829A
sin nombre de SN se toma de otras fuentes); Corsi+23 16/3; Corsi+16 15/1; THU (2603.12604) 11/10; Sanders+12 8/3;
2512.08822 8/1; SDSS-II (Taddia+15) 5/5; YSE DR1 5/4; Prentice+19 4/4. Gaia Alerts 33/15.
Rubin: por posición en ALeRCE. TNS: puente de ALeRCE, en serie, solo nuevas con ≥5 detecciones ZTF y los casos especiales.

Búsquedas web: muestras Ic-BL 2025–26 (2408.14586, 2512.08822), Finneran, compilaciones SN-GRB, Tsinghua (2603.12604),
DES/PS1/SNLS/SDSS (solo Taddia+15), nombres de los casos especiales (sin papers); API de arXiv ("broad-lined" + "Ic");
VizieR por palabras (Ic-BL, broad-lined, hypernova, gamma-ray burst supernova, stripped-envelope).

## Descartes y fallos

- CDS VizieR: "Page unavailable"; se usó `vizier.idia.ac.za`. `api.astrocats.space` cerrada (410). `api.fink-portal.org` no
  conecta (sí `api.ztf.fink-portal.org`). `export.arxiv.org/e-print`: "Rate exceeded" (se usó `arxiv.org/src`). wis-tns.org: no se intentó.
- **sne.space hoy**: 110 423 objetos hasta 2025–26, procedencia no verificada (ver sources.csv). Para fotometría se usó el JSON
  original de GitHub (hasta 2019); no existe para SDSS-II 14475, que por eso no es usable.
- PS1-MDS (Villar+25) y el paper de ML 2512.19386: no listan Ic-BL espectroscópicas. DES, SNLS: sin tabla pública encontrada.
  ASAS-SN y ATLAS: no se recorrieron sus catálogos propios (entran vía Rochester/TNS); ATLAS forzada requiere registro.
- GRBSN: 33 entradas sin subtipo Ic-BL o sin SN nombrada quedan fuera (incluye SN 2011kl, SLSN).
- Barbarino+21 (Ic normales) y Lyman/Drout/Prentice+16: no recorridos.

## Casos pedidos

| SN | Hallazgo |
|---|---|
| 2022xzc | Riesgo real. 2512.08822: "the spectra show features akin to a SN Ic rather than a SN Ic-BL", doble pico, pico r en MJD 60061 (~190 d tras el descubrimiento) y explosión incierta; no pudieron medir velocidades. TNS y BTS: Ic-BL, z=0.027; host KUG 1158+228 z=0.027753 (NED). ALeRCE: 57 detecciones en 196 d. **Conviene excluirla.** |
| 2025fxk | TNS/BTS Ic-BL, z=0.1668 (4 decimales; 1 espectro LDSS-3). NED no da host útil a 20". 7 puntos pre-máximo, r máx a +39 d en nuestra muestra y g a +24 d: evolución lenta. Sin paper. |
| 2023wtq | z=0.15 (dos decimales), M_BTS −20.7; 2 espectros EFOSC2. Sin host en NED. Dudosa. |
| 2024aeiw | z=0.2, M_BTS −21.6, 1 espectro SEDM de baja resolución. Sin host en NED. Dudosa (SLSN posible por luminosidad, no demostrado). |
| 2025wfz | z=0.3, M_BTS −22.4, 1 espectro ALFOSC. NED solo repite z=0.3 de la propia SN. Muy dudosa. |
| 2018gep | **z=0.03154** (líneas angostas del host, Ho+19, 1904.11009). El 0.0442 de la tabla 1 de 2408.14586 es un error de fila: RA, Dec y z de ese renglón son los de SN 2018etk (15:17:02.5 +03:56:38.7; nuestro z 0.04415). Nuestro 0.032 está bien a dos cifras. Anand+24 la rotula FBOT. |

## Discrepancias con nuestra muestra (no se cambió nada)

- **z**: SN 2021aug 0.03 → 0.041 (Corsi+23); SN 2018keq 0.04 → 0.0384 (2408.14586); SN 2019gcl 0.027 (BTS) vs 0.0225 (Rochester);
  SN 2018hom 0.0362 vs 0.030 (Corsi+23); SN 2025shf 0.0353 vs 0.05 (WISeREP); SN 2023iwy 0.03 vs 0.02 (Rochester);
  SN 2021acfe 0.045 vs host LEDA 1695019 0.0558; PTF12grr 0.16 vs 0.171 (Schulze+21) y vecino LEDA 0.0563;
  iPTF15dqg 0.0577 vs 0.065 (Finneran+25); PTF10ciw 0.115 vs 0.1311 (WISeREP); SN 2007ru 0.01546 vs 0.02218 (Shivvers+19);
  SN 2009ca 0.0956 vs 0.0899. SN 2021xv: Rochester da 0.061 para el host (nosotros 0.041, Anand+24).
- z de host de Rochester/OSC incompatibles, no usar: SN 2020hes 0.295, SN 2020abxc 0.268, SN 2020rfr 0.475.
- **Tipo**: SN 2018hsf e iPTF16asu SLSN-I en otros catálogos; SN 2009ca Ic-BL/SLSN; PTF10gvb y SN 2007D Ic/Ic-BL; SN 2007iq Ic/Ic-BL;
  SN 2021acpm IIP y SN 2018ell Ia en Rochester (BTS sigue diciendo Ic-BL).
- SN 2020wgz ya no está en BTS y 2408.14586 dice que puede ser SLSN: dudosa. SN 2018jaw, 2018kva y 2020adow: Ic en BTS.

## Candidatos nuevos, por utilidad

Primero z de host y óptico pre-máximo; SN sin GRB antes que SN con afterglow.

| # | SN | z | z de | fotometría (pre-máx) | nota |
|---|---|---|---|---|---|
| 1 | 1998bw | 0.0086 | host | 416 UBVRI (10) | GRB 980425, 30+ espectros; hoy solo en relleno UV/NIR |
| 2 | 2014ad | 0.0053 (Mrk 1309, varias en NED: 0.0053–0.0060) | host | 154 UBVRI+UVOT (7) | 44 espectros WISeREP; z<0.01: distancia independiente |
| 3 | 2026fqv (ZTF26aalsmpp) | 0.070971 | host | 144 gri (25) | Rubin partido en 4 diaObject |
| 4 | 2026gzf (ZTF26aaonmha) | 0.034514 | host | 39 gri (3) + Rubin ugrizy 108 | EP260321a, 20 espectros, varios papers |
| 5 | 2026abvq (ZTF26abuxile) | 0.046132 | host | 58 gri (9) | 1 espectro |
| 6 | 2012ap | 0.0121 | Rochester/papers (lineas H II según sources.csv) | 94 UBVRI+UVOT (6) | 15+ espectros |
| 7 | 1997ef | 0.01168 | host (OSC) | 57 BVR (6) | 37 espectros |
| 8 | 2016G | 0.009146 | host | 74 BVri (4) | 5 espectros; OSC llega solo a ~+5 d; z<0.01 |
| 9 | 2021htb (ZTF21aardvol) | 0.032323 | host | 18 gr (9) | Corsi+23 |
| 10 | 2010bh | 0.059 | paper (0.0592 Bufano+12) | 69 BVRiz (8) | GRB 100316D, X-shooter |
| 11 | 2026acxa (ZTF26abxkuhv) | 0.008089 | host | 52 gri (2) | reciente, en evolución; z<0.01 |
| 12 | 2005kr | 0.1338 | host | 33 ugriz (5) | SDSS-II |
| 13 | 2006nx | 0.137 | Taddia+15 | 45 ugriz (7) | SDSS-II; OSC da 0.125 |
| 14 | 2026dro (ZTF26aahinar) | 0.023 | BTS | 112 gri (5) | SEDM; confirmar z |
| 15 | 2026aakb (ZTF26abrzjia) | 0.068 | BTS | 60 gr (12) | confirmar z |

Otros usables: 2026ymc (0.0542, 52), 2026mex (0.0765, 50), 2026qfo (0.082, 35), 2018jex (0.094, 28; Corsi+23), 2026ziu (0.086, 23, solo 11 d),
2026ezd (0.0952, 20), 2019loe (0.115, 15), 2012bz (0.283, 155) y 2013cq (0.34, 16), ambas con afterglow. **Con reparos:** 2022hdn (0.161; 131
puntos, 118 d, sin espectro en WISeREP y fuera de BTS), 2021aein (0.008; casi solo g, pico 15.9, un espectro "Other").
Solo les falta un z mejor: 2025mkc (0.09, 40), 2021otc (0.4), 2026aagj (0.16), 2022vcz (0.08), 2025koz (0.1), 2026ict (0.08), 2019qg (0.08).
El tipo de las SN de 2026 viene de TNS, BTS o WISeREP, salvo 2026gzf (papers).

## Pendiente

- Ver a ojo las curvas y los espectros de los usables de 2026; las más nuevas aún evolucionan.
- z del host (líneas) para los 7 que solo fallan por z y para los `z_quality=unknown`.
- Distancias independientes para las de z<0.01 (2014ad, 2016G, 2026acxa, 1998bw, 2021aein).
- Afterglow en las SN-GRB; fotometría reciente fuera de ALeRCE (Gaia, ATLAS, SOUSA, YSE) no se contó.
- Asociaciones Rubin de PTF12as y SN 2023adta: sin relación temporal comprobada (posible host o casualidad).
- 2025fhm, 2024aihh y 2026fgk: entran solo por título de arXiv; leer los papers.
