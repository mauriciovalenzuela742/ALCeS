# Revisión de conflictos de tipo en las muestras Ic, Ib e IIb (2026-12-17)

> **La decisión es del usuario.** Este archivo solo junta la evidencia y propone una sugerencia por
> objeto. No se tocó `classes.yaml` ni ningún otro archivo. Para excluir un objeto hay que agregarlo
> a mano a `exclude` de la clase (ID ZTF para las ZTF, nombre sin "SN" para las de archivo, como
> `2005bf`).

## Fuentes y cómo leer las tablas

- **Censo**: `catalog/census/{ic,ib,iib}_census.csv` (`build_census.py`); estados `conflicto`,
  `conflicto_osc` (el otro tipo solo viene de OSC) y `ambiguo` (solo Ib/c o II).
- **Muestras**: `assemble/out/ztf_{ic,ib,iib}/sample.csv` (existen localmente; todos los objetos
  marcados en el censo con `in_sample` están en ellas), `assemble/out/csp_sesn/sample.csv`
  (tipos de Stritzinger+18, `table1.dat`) y `assemble/out/cfa_sesn/sample.csv` (tipos de Bianco+14).
- **BTS**: `catalog/objects/raw/icbl_census/bts_trans.csv` (caché del 2026-12-03). De ahí salen
  `Mabs` (`peakabs`: con el z de BTS, sin extinción del huésped), `rise` y `fade` (días).
  Referencia de la clase en BTS (misma tabla): Ia Mabs med. −19.18 (p16–p84: −19.52 a −18.66);
  Ic −17.48 (−18.45 a −16.75); Ib −17.29 (−18.04 a −16.34); IIb −17.36 (−18.14 a −16.57);
  Ic-BL −18.46 (−19.22 a −17.43); Ia-91bg −17.84 (−18.39 a −17.17).
- **Rochester**: `rochester_snredshiftall.html` (caché del 2026-12-03); de ahí la fecha de
  descubrimiento (`desc.`) y el z de Rochester.
- **OSC**: `osc_catalog_min.json`. Para las ZTF el tipo de OSC repite exactamente el de Rochester
  en todos los casos de abajo, así que no lo cuento como confirmación independiente.
- **Fink (TNS)**: `fink_ztf_{Ic,Ib,IIb,icbl}.csv` = objetos que Fink lista con la clase TNS dada
  (consulta del 2026-12-09). Es la única pista local del tipo actual en TNS. Consulta extra al API
  público de Fink (`/api/v1/objects`, 2026-12-17): `d:tns` viene vacío para casi todos; solo
  ZTF26aajqkrx da `SN II`.
- **Literatura local**: Shivvers+19 (`J_MNRAS_482_1545.tsv`, muestra de Berkeley con
  clasificaciones revisadas), Modjaz+16 (`J_ApJ_832_108.tsv`), Taddia+15 (`arxiv/1408.4084`),
  Gaia Alerts (`gaia.csv`).
- **No verificado**: las páginas de objeto de TNS (`wis-tns.org/object/...`) y de WISeREP
  (`wiserep.org/object/...`) devolvieron HTTP 403 el 2026-12-17; no pude ver los reportes de
  clasificación ni los espectros. La página anual de Rochester sí responde, pero tiene los mismos
  datos que la caché. Los enlaces se dejan para revisión manual.

Enlaces por objeto: TNS `https://www.wis-tns.org/object/<año+letras>`, ALeRCE
`https://alerce.online/object/<ZTF>`, Rochester `https://www.rochesterastronomy.org/sn<año>/index.html#<nombre>`.

### Un patrón a tener en cuenta (hipótesis, no verificada)

En 9 Ic (8 Ia y 1 Ia-91bg), 2 Ib (1 Ia y 1 Ia-91bg) y 1 IIb (Ia) de ZTF, BTS da el tipo de la clase
y Rochester (más OSC, que lo repite) da Ia. En 9 de esas 12 Fink lista el objeto con la clase TNS *de la muestra* (p. ej., "SN Ic"),
o sea que TNS probablemente coincide con BTS. Una explicación posible es que Rochester se quedó con
una clasificación inicial que después se corrigió. No lo pude confirmar porque TNS da 403. Por eso,
cuando la fotometría de BTS es típica de la clase, sugiero **mantener**; cuando es más parecida al
otro tipo (sobre todo el brillo al máximo), sugiero **excluir** o **revisar el espectro**.

---

## Ic (`ztf_ic` + `csp_sesn`/`cfa_sesn`)

Censo: 250 objetos en las muestras: 16 `conflicto`, 4 `conflicto_osc`, 6 `ambiguo`. SN 2026fau ya
está en `exclude`.

### Conflictos (16, todos en la muestra)

| objeto | tipos por fuente | z / desc. | muestra | evidencia | sugerencia |
|---|---|---|---|---|---|
| SN2005em | CSP (Stritzinger+18): Ic; Shivvers+19: **Ic-pec**; Rochester: IIb; OSC: Ic Pec/IIb/Ic/II; Taddia+15: Zheng+08 la da como Ic y Morrell+05 como IIb (la dejan fuera de su muestra) | 0.026 / 2005-09-27 | csp_sesn (97 pts) | La reclasificación más reciente que hay localmente (Shivvers+19) la da como Ic peculiar | **revisar espectro** (si es peculiar, excluirla como se hizo con 2005bf en Ib) |
| SN2007ag | CSP (Stritzinger+18): Ic; CfA (Bianco+14): **Ib**; Shivvers+19: **Ib**; Rochester: Ib; OSC: Ib | 0.0207 / 2007-03-07 | csp_sesn (46 pts) | **Está en las dos muestras**: en Ic con la fotometría de CSP y en Ib con la de CfA. Tres fuentes la dan como Ib | **excluir de Ic** (`2007ag`); queda en Ib por CfA |
| SN2018ebt / ZTF18abjrbza | BTS: Ic; Fink (TNS): Ic; Rochester: Ic-BL; OSC: Ic BL / Ib/c | 0.01 / 2018-07-20 | ztf_ic (21 pts, solo g, sin máximo) | Mabs −18.59 (alto para Ic, típico de Ic-BL); sin `rise` | **revisar espectro** (BL o no) |
| SN2018gcj / ZTF18absliyc | BTS: Ic; Rochester: **Ia-pec**; OSC: Ia Pec; no está en la lista Ic de Fink | 0.08 / 2018-09-03 | ztf_ic (17 pts) | **Mabs −19.15**, igual a la mediana de las Ia de BTS; rise 12 d | **excluir** (`ZTF18absliyc`) |
| SN2019ieh / ZTF19abauylg | BTS: Ic; Rochester: **Ic-BL**; OSC: Ic BL | 0.044 BTS, 0.032 Rochester / 2019-06-26 | ztf_ic (41 pts) | **Mabs −19.93** (≈ −19.2 con el z de Rochester): fuera de las Ic de BTS; rise 9.7, fade 12 | **excluir** (`ZTF19abauylg`), o revisar espectro |
| SN2019wzj / ZTF19acyogrm | BTS: Ic; Gaia Alerts (Gaia19fth): SN Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia / Ic | 0.02 / 2019-12-18 | ztf_ic (41 pts) | Mabs −17.36, rise 10.6, fade 13.6: típicos de Ic. Tres fuentes la dan como Ic | **mantener** |
| SN2020acfp / ZTF20acwofhd | BTS: Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia | 0.0328 / 2020-12-10 | ztf_ic (45 pts) | Mabs −17.57, fade 17.5: típica de Ic, demasiado débil para una Ia normal | **mantener** |
| SN2020adow / ZTF20adadrhw (ASASSN-20qj) | BTS: Ic; Fink (TNS): Ic; Rochester: **Ic-BL**; OSC: Ic BL | 0.0075 / 2020-12-26 | ztf_ic (87 pts) | Mabs −17.84; rise 7.0 y fade 8.1, rápidos (como Ic-BL). Objeto muy bien muestreado: pesa en la plantilla | **revisar espectro** |
| SN2020mbe / ZTF20aaetirf | Muestra: Ic; Rochester: Ic; Fink (TNS): Ic; OSC: IIb / Ic; **BTS actual: SN II, con IAU = SN2026fau** | 0.022 / 2020-01-10 | ztf_ic (**2 pts**, 2 noches) | Huésped NGC 819 con varias SN a < 7": SN2016hkn (IIb, Rochester le asigna Gaia20aez y un máximo en 2020-01), SN2020mbe, SN2026fau (II, ya excluida) y SN2007hb (Ic). Identidad confusa y casi sin datos | **excluir** (`ZTF20aaetirf`) |
| SN2020txx / ZTF20accoccp | BTS: Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia | 0.0639 / 2020-09-19 | ztf_ic (14 pts) | Mabs −18.47: en el borde brillante de las Ic y el débil de las Ia; rise 13.4, fade 9.7 | **revisar espectro** |
| SN2021acvl / ZTF21acjoorl | BTS: Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia | 0.0097 / 2021-10-31 | ztf_ic (13 pts) | Mabs −15.99: muy débil para una Ia | **mantener** |
| SN2021diu / ZTF21aalkjbl | BTS: Ic; Fink (TNS): Ic; Rochester: **Ia-91bg**; OSC: Ia-91bg | 0.0374 / 2021-02-19 | ztf_ic (10 pts) | Mabs −17.47 y fade 8.6: compatibles con Ic y con 91bg; rise > 6 | **revisar espectro** |
| SN2021mxx / ZTF21abcgaln | BTS: Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia | 0.00965 / 2021-05-22 | ztf_ic (56 pts) | Mabs −17.17 (débil para Ia normal), rise 8.4, fade 7.1 (rápido). Muy bien muestreada: pesa en la plantilla | **revisar espectro** (si no se puede, mantener) |
| SN2021tgf / ZTF21abklcjq | BTS: Ic; Fink (TNS): Ic; Rochester: Ia; OSC: Ia | 0.0251 / 2021-07-13 | ztf_ic (41 pts) | Mabs −16.70, fade 16.0: típica de Ic | **mantener** |
| SN2022xkt / ZTF22abmxsoc | BTS: Ic; Fink (TNS): Ic; OSC: Ic; Rochester: Ia | 0.014 (Rochester da 0.018 del huésped) / 2022-10-13 | ztf_ic (31 pts) | Mabs −16.63 (≈ −17.2 con z 0.018): típica de Ic; aquí OSC no sigue a Rochester | **mantener** |
| SN2026fau / ZTF26aajqkrx | Muestra: Ic; BTS actual: **SN II**; Rochester: II; Fink (TNS) API: SN II | 0.022 / 2026-03-07 | ztf_ic (28 pts) | Ya está en `exclude` | **ya excluida** |

### `conflicto_osc` en la muestra (4)

| objeto | tipos por fuente | muestra | evidencia | sugerencia |
|---|---|---|---|---|
| SN2005az | CfA: Ic; Modjaz+16: Ic; Rochester: Ic; OSC: Ic / Ib | cfa_sesn | Solo OSC menciona Ib | **mantener** |
| SN2007hb | CfA: Ic; Shivvers+19: Ic; arXiv:1206.2643: Ic; Rochester: Ib/c; OSC: Ic / Ib/c / Ia | cfa_sesn | El "Ia" sale de un alias de OSC, SN2007ir, que Rochester ubica en otra galaxia (UGC 2033, Ia) | **mantener** |
| SN2018cem / ZTF18aaxiuyp | BTS: Ic; Rochester: Ic; OSC: Ia / Ic | ztf_ic | Mabs −17.05 | **mantener** |
| SN2019hbr / ZTF19aawsday | BTS: Ic (pero con IAU = SN2007G); Rochester: Ic (2019hbr y 2007G); OSC: II / Ic | ztf_ic | "Varios IAU": SN2007G es otra Ic del mismo huésped (UGC 68, desc. 2006-12). La fotometría de la muestra es de 2019 (máximo MJD 58650), o sea de 2019hbr | **mantener** (la unión con SN2007G es un error de nombre en BTS) |

### `ambiguo` en la muestra (6)

| objeto | tipos por fuente | muestra | evidencia | sugerencia |
|---|---|---|---|---|
| SN2004gt | CSP y CfA: Ic; Modjaz+16 y Shivvers+19: Ic; Rochester: Ic; OSC: Ic / Ib/c | csp_sesn, cfa_sesn | — | **mantener** |
| SN2006ir | CSP y CfA: Ic; Shivvers+19: Ic; Rochester: Ib/c | csp_sesn, cfa_sesn | — | **mantener** |
| SN2007gr | CfA: Ic; Modjaz+16 y Shivvers+19: Ic; Rochester: Ib/c | cfa_sesn | — | **mantener** |
| SN2007hn | CSP: Ic; Rochester y OSC: Ib/c | csp_sesn | No está en Shivvers ni en Modjaz | **mantener** |
| SN2019bgl / ZTF19aakpcuw | BTS: Ic; Rochester y OSC: Ib/c | ztf_ic | Mabs −17.53 | **mantener** |
| SN2020scb / ZTF20abwxywy | BTS: Ic; Fink (TNS): Ic; Rochester y OSC: Ib/c | ztf_ic | Mabs −17.79 | **mantener** |

Notas "varios IAU" con estado `ok` (fuera de las tablas): SN2019abb = SN2018ltk (Rochester las lista
como el mismo objeto, ZTF19aadwtoe) y SN2025zky / SN2026doo (ZTF25abvcnay; la fotometría de la
muestra es de 2025-10). No parecen problemas, pero conviene mirarlas si se revisan las uniones.

---

## Ib (`ztf_ib` + `csp_sesn`/`cfa_sesn`)

Censo: 223 objetos en las muestras: 8 `conflicto`, 4 `conflicto_osc`, 14 `ambiguo`. SN 2005bf ya
está en `exclude`.

### Conflictos (8, todos en la muestra)

| objeto | tipos por fuente | z / desc. | muestra | evidencia | sugerencia |
|---|---|---|---|---|---|
| SN2001ej | CfA (Bianco+14): Ib; Shivvers+19: Ib; Rochester: Ic; OSC: Ib / Ic | 0.0134 / 2001-09-17 | cfa_sesn | Las dos fuentes con espectros revisados dan Ib | **mantener** |
| SN2006el | CfA (Bianco+14): Ib; Shivvers+19: **IIb**; Rochester: IIb; OSC: IIb / II | 0.0172 / 2006-08-25 | cfa_sesn | Shivvers+19 (la reclasificación más reciente que hay localmente) y Rochester la dan como IIb | **excluir de Ib** (`2006el`); se podría pasar a IIb si se confirma |
| SN2006fo | CSP y CfA: Ib; Shivvers+19: Ib; Taddia+15: Ib; Rochester: Ic; OSC: Ib / Ic | 0.0207 / 2006-09-16 | csp_sesn, cfa_sesn | Cuatro fuentes la dan como Ib | **mantener** |
| SN2018aks / ZTF18aabxlsv | BTS: Ib; Fink (TNS): Ib; Rochester: Ic; OSC: Ic | 0.048 (Rochester 0.06) / 2018-03-22 | ztf_ib (**4 pts**, solo r) | Mabs −18.01; rise 2.8, fade > 48 | **revisar** (aporta poco: 4 puntos) |
| SN2018ghd / ZTF18abvkmgw | BTS: Ib; Rochester: **II**; OSC: II | 0.0385 / 2018-09-14 | ztf_ib (9 pts) | Mabs −17.35; sin `rise` | **revisar espectro** |
| SN2019bwi / ZTF19aamgghn | BTS: Ib; Rochester: **Ia-91bg**; OSC: Ia-91bg | 0.0297 / 2019-03-14 | ztf_ib (24 pts) | Mabs −17.86, rise 13.7, fade 11.0: compatibles con las dos | **revisar espectro** |
| SN2019odp / ZTF19abqwtfu | BTS: Ib; Fink (TNS): **Ic-BL** (en la lista de Fink de TNS "SN Ic-BL", no en la de Ib); Rochester: Ic-BL; OSC: Ic BL | 0.0144 / 2019-08-21 | ztf_ib (84 pts) | Mabs −18.09 (brillante para Ib); muy bien muestreada, pesa en la plantilla. Dos fuentes, una de ellas TNS, la dan como Ic-BL | **revisar espectro**; si no se puede, **excluir** (`ZTF19abqwtfu`) |
| SN2020jqx / ZTF20aazhyrs | BTS: Ib; Fink (TNS): Ib; Rochester: Ia; OSC: Ia | 0.0599 / 2020-05-11 | ztf_ib (16 pts) | **Mabs −18.76**: más brillante que el 84 % de las Ib, típico de Ia | **revisar espectro** (si no se puede, excluir) |

### `conflicto_osc` en la muestra (4)

| objeto | tipos por fuente | muestra | evidencia | sugerencia |
|---|---|---|---|---|
| SN2005hg | CfA: Ib; Shivvers+19: Ib; Rochester: Ib; OSC: Ib / Ib/c / Ic | cfa_sesn | — | **mantener** |
| SN2006gi | CfA: Ib; Rochester: Ib; OSC: Ib / Ic | cfa_sesn | No está en Shivvers | **mantener** |
| SN2006lc | CSP y CfA: Ib; Shivvers+19: Ib; arXiv:1206.2643: Ib (He débil, según Leloudas+11); Rochester: Ib/c | csp_sesn, cfa_sesn | — | **mantener** |
| SN2021uvy / ZTF21abmlldj | BTS: **Ib-pec**; Rochester: Ib-pec (z 0.255?); OSC: SLSN-I | ztf_ib (68 pts) | **Mabs −20.12, rise ≈ 46 d**: nada típica de Ib. Peculiar según BTS y Rochester | **excluir** (`ZTF21abmlldj`), por el mismo criterio que 2005bf |

### `ambiguo` en la muestra (14)

Todas tienen Ib en la muestra y Ib/c en Rochester u OSC. Para las de archivo, Shivvers+19 da Ib
para 2004gv, 2005bf, 2006ep, 2006lv, 2007Y, 2007kj y 2009iz. 2008gc (CSP: Ib; Rochester: Ib/c) no
está en Shivvers. Sugerencia: **mantener**, salvo 2005bf (ya excluida). Las ZTF:

| objeto | tipos | muestra | evidencia | sugerencia |
|---|---|---|---|---|
| SN2018beh / ZTF18aahpbwz | BTS: Ib; Fink (TNS): Ib; Rochester: Ib/c | ztf_ib (`n_phot` vacío) | Mabs −19.47 (muy brillante para Ib); la muestra no tiene fotometría | **revisar** (quizá ya no entra por falta de datos) |
| SN2018hjx / ZTF18acbvahw | BTS: Ib; Rochester: Ib/c | ztf_ib (23 pts) | Mabs −16.98 | **mantener** |
| SN2019yvs / ZTF19adcfsad | BTS: Ib; Rochester: Ib/c | ztf_ib (23 pts) | Mabs −17.19 | **mantener** |
| SN2020fkb / ZTF18aarlpzd | BTS: Ib; Fink (TNS): Ib; Rochester: Ib/c | ztf_ib (40 pts) | NGC 3690 (Arp 299). Mabs −16.68 | **mantener** |
| SN2021ttw / ZTF21abmxiuf | BTS: Ib; Gaia Alerts: Ib; Fink (TNS): Ib; Rochester: Ib/c | ztf_ib (64 pts) | Mabs −18.59, rise ≈ 35 d, fade 61 d: lenta y brillante para una Ib | **revisar** (posible Ib atípica) |
| SN2022qdg / ZTF22aaxtias | BTS: Ib; Fink (TNS): Ib; OSC: Ib; Rochester: Ib/c | ztf_ib (35 pts) | Mabs −16.67 (Rochester da z 0.022 del huésped, contra 0.012) | **mantener** |

---

## IIb (`ztf_iib` + `csp_sesn`/`cfa_sesn`)

Censo: 176 objetos en las muestras: 8 `conflicto`, 4 `conflicto_osc`, 22 `ambiguo`.

### Conflictos (8, todos en la muestra)

| objeto | tipos por fuente | z / desc. | muestra | evidencia | sugerencia |
|---|---|---|---|---|---|
| SN2004ff | CSP: IIb; Shivvers+19: IIb; Rochester: Ic; OSC: IIb / Ic | 0.0227 / 2004-10-30 | csp_sesn | — | **mantener** |
| SN2005bj | CSP (Stritzinger+18): IIb; Rochester: Ic; OSC: Ic | 0.0222 / 2005-04-11 | csp_sesn (72 pts) | No está en Shivvers ni en Modjaz. Solo CSP la da como IIb | **revisar espectro** |
| SN2008ax | CfA: IIb; Shivvers+19: IIb; Taddia+15: IIb; Rochester: Ib; OSC: IIb / II / Ib / II P | 0.0021 / 2008-03-03 | cfa_sesn | IIb muy estudiada (el H desaparece pronto, de ahí el Ib de Rochester) | **mantener** |
| SN2008bo | CfA: IIb; Shivvers+19: IIb; Rochester: Ib; OSC: IIb / Ib / Ib/c | 0.005 / 2008-03-31 | cfa_sesn | — | **mantener** |
| SN2019agh / ZTF19aaeoqqj | BTS: IIb; Rochester: **Ia**; OSC: Ia | 0.0306 / 2019-01-25 | ztf_iib (**4 pts**, 3 noches) | Mabs −17.08; rise > 3; casi sin datos | **excluir** (`ZTF19aaeoqqj`) |
| SN2019rsq / ZTF19acbumks | BTS: IIb; Rochester: **Ic-BL**; OSC: Ic BL | 0.031 / 2019-10-01 | ztf_iib (**4 pts**) | Mabs −16.83, rise > 2.9; casi sin datos | **excluir** (`ZTF19acbumks`) |
| SN2021rjj / ZTF21abidrcn | BTS: IIb; Fink (TNS): IIb; Rochester: Ib; OSC: Ib | 0.058 / 2021-06-27 | ztf_iib (42 pts) | **Mabs −19.14**: más brillante que el 84 % de las IIb de BTS | **revisar espectro** |
| SN2021udc / ZTF21abnuldi | BTS: IIb; Fink (TNS): IIb; Rochester: **IIP**; OSC: II P | 0.035 (Rochester 0.03) / 2021-07-26 | ztf_iib (25 pts) | Mabs −18.51, rise 6.4, fade 15 | **revisar espectro** |

### `conflicto_osc` en la muestra (4)

| objeto | tipos por fuente | muestra | evidencia | sugerencia |
|---|---|---|---|---|
| SN2006bf | CSP y CfA: IIb; Rochester: IIb; OSC: IIb / Ib | csp_sesn, cfa_sesn | — | **mantener** |
| SN2009Z | CSP: IIb; Rochester: II-pec?; OSC: II / II Pec? / IIb | csp_sesn | No está en Shivvers | **mantener** (si hay dudas, revisar espectro) |
| SN2018fer / ZTF18abtvstb | BTS, Rochester, Gaia Alerts y Fink (TNS): IIb; OSC: Ia / IIb | ztf_iib (3 pts) | Tipo firme; aporta poco (3 puntos) | **mantener** |
| SN2019bao / ZTF19aaknate | BTS, Rochester y Gaia Alerts: IIb; OSC: IIb / II Pec | ztf_iib (31 pts) | — | **mantener** |

### `ambiguo` en la muestra (22)

En 21 de 22, Rochester u OSC dan "II" a secas, que es compatible con IIb. Para las de archivo,
Shivvers+19 da IIb para 2001gd, 2004ex, 2006T, 2008aq y 2008cw. Sugerencia general: **mantener**.
Hay una excepción importante:

| objeto | tipos por fuente | z / desc. | muestra | evidencia | sugerencia |
|---|---|---|---|---|---|
| **SN2024gzk / ZTF19abgbbzy** | Rochester: IIb (desc. 2024-04-12); Fink (TNS): IIb; OSC: IIb; BTS: **SN II con IAU = SN2019lqo** (máximo en 2024-04); Rochester: SN2019lqo = II (Gaia19dcu, desc. 2019-07); Gaia Alerts: Gaia19dcu = SN II, SN2019lqo | 0.0103 | ztf_iib (6 pts) | Mismo ID ZTF para **dos SN en NGC 3690**: SN2019lqo (II, 2019) y SN2024gzk (IIb, 2024). **La fotometría de la muestra es de 2019** (`first_det_mjd` = `mjd_peak_r` = 58679, 2019-07-24): o sea, es de la SN II, con la etiqueta IIb de la de 2024 | **excluir** (`ZTF19abgbbzy`), o reconstruir su ventana en 2024 |

Las demás ZTF con II en Rochester (SN2018gjx, 2018iby, 2019ply, 2019yc, 2021eba, 2021sjt, 2021ugl,
2021uqw, 2021ybc, 2022yeg, 2024iss) o en OSC (2020fqv, 2021vgn) tienen IIb en BTS, la mayoría
también en Fink (TNS), y Mabs entre −15.0 y −18.1. SN2019yc tiene solo 3 puntos y SN2018gjx no tiene
`rise`. Las de archivo con II (2005Q, 2006ba, 2009K) son IIb en CSP o CfA.

---

## Resumen de sugerencias (para que decida el usuario)

| clase | excluir (ID para `exclude`) | revisar espectro | mantener |
|---|---|---|---|
| Ic | `2007ag` (Ib en CfA, Shivvers, Rochester), `ZTF18absliyc` (2018gcj, Mabs de Ia), `ZTF19abauylg` (2019ieh, Mabs −19.9, Ic-BL en Rochester), `ZTF20aaetirf` (2020mbe, 2 pts, identidad confusa); ya excluida `ZTF26aajqkrx` | 2005em, 2018ebt, 2020adow, 2020txx, 2021diu, 2021mxx | 2019wzj, 2020acfp, 2021acvl, 2021tgf, 2022xkt y todas las `conflicto_osc`/`ambiguo` |
| Ib | `2006el` (IIb en Shivvers+19), `ZTF21abmlldj` (2021uvy, Ib-pec, Mabs −20.1) | 2018aks, 2018ghd, 2019bwi, 2019odp (o excluir), 2020jqx (o excluir), 2018beh, 2021ttw | 2001ej, 2006fo y el resto |
| IIb | `ZTF19aaeoqqj` (2019agh, 4 pts), `ZTF19acbumks` (2019rsq, 4 pts), `ZTF19abgbbzy` (fotometría de otra SN) | 2005bj, 2021rjj, 2021udc | 2004ff, 2008ax, 2008bo y el resto |

## Lo que no se pudo verificar

- **TNS y WISeREP**: HTTP 403 en las páginas de objeto. No vi los reportes de clasificación (fecha,
  grupo, tipo), así que no sé si las "Ia" de Rochester son clasificaciones iniciales ya corregidas.
  El tipo TNS actual solo se infiere de las listas de Fink del 2026-12-09.
- **Espectros**: ninguno revisado. Las sugerencias de "revisar espectro" quedan pendientes de
  WISeREP con login o de la API de WISeREP (`reference_wiserep_api`).
- **BTS en el cluster**: la muestra local `ztf_ic` todavía tiene "Ic" para ZTF20aaetirf y
  ZTF26aajqkrx, pero la caché de BTS del 2026-12-03 ya las da como SN II. Las muestras se armaron
  con otra versión de BTS.
- **Mabs**: es la de BTS, con su z y sin extinción del huésped; con el z de Rochester cambia en
  algunos objetos (2019ieh, 2018aks, 2022xkt).

## Apéndice: conflictos fuera de las muestras (no afectan el entrenamiento)

Solo `conflicto` (no `conflicto_osc`), según el censo. Sirve para no sumar estos objetos al
ampliar la muestra. `[muestra ZTF x]` indica que el objeto está en la muestra ZTF de otra clase.

### Ic: 52 objetos fuera de la muestra con `conflicto`

| tipos en conflicto | n | objetos |
|---|---|---|
| Ia | 16 | PTF10vqv, SN1990U, SN1996bx, SN1999as, SN2001ch, SN2003ds, SN2004fq, SN2005gt, SN2006P, SN2007nm, SN2007tx, SN2010R, SN2019gip, SN2020axo (ZTF20aahggbm), SN2020rvf, SN2021nqo (ZTF21abcrhpk) |
| Ib | 14 | SN1987M, SN1988L, SN1990B, SN1997dq, SN1998bw, SN2001fw, SN2005hg, SN2006gi, SN2006nx, SN2007qx, SN2010eh, SN2018aks [muestra ZTF ib], ZTF22absibqa [muestra ZTF ib], ZTF25aavgfqk [muestra ZTF ib] |
| Ic-BL | 10 | SN2010ah, SN2011it, SN2014cp, SN2016P, SN2017iuk, SN2017ixv, SN2018etk (ZTF18abklarx) [muestra ZTF icbl], SN2019azq, SN2021acfe (ZTF21aciuhqw) [muestra ZTF icbl], SN2025oq (ZTF25aaccmjq) [muestra ZTF icbl] |
| II | 5 | SN1996D, SN2005bb, SN2007ms, SN2007qv, SN2008fz |
| Ibn | 2 | SN2002ao, SN2006jc |
| SLSN-I | 2 | SN2015bn, SN2018hpq (ZTF18acapyww) |
| IIb | 1 | CSS141005:022316-070520 |
| Ca-rich | 1 | SN2018gwo |
| SLSN-II | 1 | SN2019aje |

### Ib: 65 objetos fuera de la muestra con `conflicto`

| tipos en conflicto | n | objetos |
|---|---|---|
| Ic | 27 | SN1962L, SN1964L, SN1983I, SN1983V, SN1995F, SN1995bb, SN1996aq, SN1997X, SN1997ef, SN1999ex, SN2000ew, SN2001ai, SN2001em, SN2001eq, SN2002jz, SN2003is, SN2004bf, SN2004gn, SN2005az, SN2006qk, SN2006tq, SN2007ke, SN2007qw, SN2008eb, SN2008hn, SN2012F, SN2012fh |
| IIb | 13 | iPTF13edf, LSQ14rw, SN2000H, SN2001ih, SN2006bf, SN2009gi, SN2009gl, SN2010O, SN2010P, SN2010cn, SN2015Y, SN2015ah, SN2021rjj (ZTF21abidrcn) [muestra ZTF iib] |
| Ia | 8 | SN1966J, SN1990U, SN2005mn, SN2007pl, SN2008bt, SN2008fh, SN2018jgs (ZTF18acsycnc), SN2019szf (ZTF19acgjosf) |
| Ibn | 6 | PS1-12sk, SN2000er, SN2006jc, SN2014av, SN2014bk, SN2016Q |
| Ca-rich | 4 | SN2019hty, SN2023xwi (ZTF23abrgldj), SN2024uj (ZTF24aabuxza), SN2025coe (ZTF25aahsvoc) |
| II | 3 | SN2002jv, SN2005la, SN2006dk |
| IIn | 2 | SN2006dn (ZTF18acbwvsp), SN2016cyj |
| Ic-BL | 1 | SN2016coi |
| SLSN-I | 1 | ZTF24aapadbb |

### IIb: 32 objetos fuera de la muestra con `conflicto`

| tipos en conflicto | n | objetos |
|---|---|---|
| Ib | 10 | PS15bgt, SN2000ds, SN2002hz, SN2005ae, SN2006dj, SN2008ay, SN2009lw, SN2011bp, SN2011ei, SN2011ft |
| Ic | 8 | SN2002jz, SN2003bg, SN2004C, SN2004bm, SN2005lr, SN2009lj, SN2010hc, SN2012fh |
| Ib/c | 7 | SN1997dd, SN1999P, SN2001ig, SN2003dr, SN2010as, SN2010ik, SN2013bl |
| IIn | 2 | PSN J00340484-0942179, SN2001ad |
| Ibn | 1 | SN2002ao |
| Ia | 1 | SN2002au |
| Ia-91bg | 1 | SN2009fl |
| IIP | 1 | SN2013gg |
| SLSN-I | 1 | SN2019hge (ZTF19aawfbtg) |
