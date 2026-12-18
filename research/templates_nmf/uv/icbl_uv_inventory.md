# Inventario de insumos UV (1600–3300 Å en reposo) para Ic-BL

Fecha: 2026-12-18. Tareas A1 (parte HST/Swift) y A2 del plan UV. Las filas de catálogo están en
`catalog/sources.csv`:
- actualizadas: `dessart17_icbl_wc_models`, `hst_stis_sn2002ap_sins`, `hst_stis_sn2014ad_kwok22`,
  `hst_g280_sn2017iuk`, `hst_grb030329_sn2003dh`;
- nuevas: `dessart19_slsn_ic_magnetar_models`, `swift_sousa_icbl_uv`.

Las fases marcadas "calc." las calculé yo con las fechas citadas; no están publicadas así.

## 1. Modelos

| Modelo | ¿Público? | Acceso | Contenido | λ | ¿Sirve para Ic-BL? |
|---|---|---|---|---|---|
| **Dessart+17** (arXiv:1703.08932, A&A 2017) | **No encontrado** | — | 6 modelos (Tabla 2 del TeX): r0e2, r0e4, r4e4, r6e4, r6ze4, r6e4BH; M_e 2.6–9.9 M☉, E_kin 4–14×10⁵¹ erg, ⁵⁶Ni 0.12–0.70 M☉; CMFGEN desde 1–4 d | Desconocido; el paper solo muestra el óptico y el UV en algunas figuras | Sí, pero no está disponible |
| Dessart 2019, SLSN Ic con magnetar (arXiv:1812.03749) | Sí, CC-BY-4.0 | [Zenodo 5525011](https://zenodo.org/records/5525011), 13 tgz de 6–31 MB | Misma eyecta r0 de Dessart+17 (r0e1, r0e2, r0e4 y variantes), **todos con magnetar**. El r0e2n sin magnetar no está en Zenodo | 1000–25 100 Å | No: el magnetar calienta la eyecta y vuelve el UV mucho más azul |
| Dessart+20, estrellas de He (he9–he12) | Sí, ya local | `catalog/objects/raw/dessart20_cmfgen/` | Plan B del plan (A2) | 1000 Å–2.5 µm | Forma de Ic normal, no de Ic-BL |
| Mazzali / Nakamura+01 (1998bw) | Solo el PDF | [Zenodo 14454985](https://zenodo.org/records/14454985), `fulltext.pdf` | Sin espectros sintéticos | — | No |
| Teffs+20, Barnes+18, Shankar+21 (jets/Ic-BL) | No encontrados en Zenodo | — | — | — | No verificado |

**Dessart+17, cómo se buscó:**
- El abstract en arXiv y el TeX (`ms.tex`) no tienen enlace ni declaración de datos; la versión de A&A respondió 403.
- Zenodo API (`creators.name:Dessart`): 48 registros revisados; ninguno es de 2017 ni de las explosiones WC.
- Zenodo por texto (`1998bw`, `Wolf-Rayet explosion CMFGEN`, `Ic-BL models`): sin resultados.
- La web de modelos de Dessart (`www-n.oca.eu/supernova/...`, citada por el buscador para el trabajo de 2019) responde "Not found", y Wayback estaba fuera de línea.

Conclusión: hay que pedirlo al autor, o usar el plan B (he9–he12).

**Formato frente a `uv_prior.read_model`:**
- Los tarballs de Dessart 2019 (comprobado con `r0e2ep3cl.tgz`, que luego borré) usan la misma estructura que Dessart+20:
  - `<modelo>_list`, con el día tras la explosión y el nombre del espectro, a veces con `#` al inicio;
  - `<nombre>.fl`, con dos columnas: λ [Å] y F_λ.
- `read_model` los leería tal cual. Si Dessart+17 llega en el mismo formato de Dessart, tampoco haría falta cambiarlo.

No descargué nada de modelos a `catalog/objects/raw/dessart17_cmfgen/`: no hay nada público.

## 2. HST

Productos 1D bajados de MAST (`mast:HST/product/...`, los HASP en `.../product/hasp/`), todos PUBLIC, a
`research/templates_nmf/catalog/objects/raw/hst_uv_icbl/<sn>/` (34 MB en total).

| SN | z (ref.) | E(B−V) MW / huésped (ref.) | Programa e instrumento | MJD | Fase | λ obs. → reposo | Calidad bajo 3300 Å | Local |
|---|---|---|---|---|---|---|---|---|
| 2002ap | 0.002192 (Foley+03) | 0.071 / 0.008 (Foley+03) | 9114 SINS, STIS G230LB + G430L (+ G140L) | 52306.79–52306.92 | −4.1 d desde máx. B (MJD 52310.93; calc.) | G230LB 1666–3070, G430L 2902–5711 (reposo ≈ obs.) | G230LB S/N mediano 5; G140L sin señal | `sn2002ap/o6gl40010_sx1`, `o6gl40040_sx1`, HASP `sg140l-g230lb-g430l_o6gl40` |
| 2002ap | | | 9114, STIS G430L (+ G140L) | 52316.80–52316.93 | +5.9 d (calc.) | 2901–5711 | Solo hasta 2900 Å (S/N 10) | `o6gl42010_sx1` |
| 2002ap | | | 9114, STIS G230LB | 52318.81–52318.87 | +7.9 d (calc.) | 1680–3060 | **Sin x1d en MAST**: la traza cae en la fila ~985–995 de 1201, fuera de la rendija. Hay que extraerla a mano de los sx2 | `o6gl43010_sx2`, `o6gl43020_sx2` |
| 2002ap | | | 9114, G230L/G140L/G430L | 52511–52649 | +200 a +338 d | | S/N ≈ 0.5: inútil | x1d bajados |
| 2014ad | 0.005723 (Kwok+22) | E(B−V) total 0.22 ± 0.06 (Kwok+22) | 13351, STIS G230L + G430L + G750L | 56735.45–56735.53 | +0.3 d desde máx. B (MJD 56735.11; Kwok+22 dice +1 d) | G230L 1580–3156 → 1571–3138 en reposo; unido 1583–10234 | S/N mediano 7 (1700–3150) | `sn2014ad/ocb301010_x1d`, `ocb301020_x1d`, `ocb301030_sx1`, `ocb301040_sx1`, HASP `sg230l-g430l-g750l_ocb301` |
| 2014ad | | | 13351, ídem | 56741.29–56741.51 | +6.2 d (Kwok+22: +7 d) | ídem | S/N 4–6; ocb302020/040 fallidas (EXPTIME 0) | `ocb302010_x1d`, `ocb302030_x1d`, `ocb302050_sx1`, `ocb302060_sx1`, HASP `..._ocb302` |
| 2017iuk (GRB 171205A) | 0.0368 (D'Elia+18) | 0.0434 / no corregida (D'Elia+18) | 15349, WFC3/UVIS G280 (sin rendija) | 58112.88 | 19.8 d en reposo tras el GRB; ≈ +6 d desde máx. V (13.6 d; D'Elia+18; calc.) | 2000–4000 → 1929–3858 | **Sin espectro 1D**: solo FLT/FLC (6 × 168 MB) y DRZ (220 MB). Hay que extraerlo y restar el host | No bajado (> 50 MB) |
| 2003dh (GRB 030329) | 0.1685 (Greiner+03 vía Matheson+03) | 0.025 / 0.04 ± 0.08 (Matheson+03) | 9405, STIS G430L (11 exp.) | 52750.34–52750.54 | 19.6 d en reposo tras el GRB; ≈ +6 d desde máx. (GRB ≈ −14 d en reposo; calc.) | 2897–5704 → 2482–4878 | **Inservible sin reprocesar**: exposiciones CCD sueltas sin rechazo de rayos cósmicos, y el coadd HASP da flujo mediano 0. Además mezcla afterglow, SN y host | `sn2003dh/` (x1d + HASP) |

Otras búsquedas en MAST (CAOM, espectros HST/IUE/SWIFT/HLSP a ≤ 5″):
- **Sin ningún espectro HST:** 2016jca, 2020bvc, 2018gep, 1998bw, 2006aj, 2009bb, 2012ap, 2013dx, 2016coi, 2023pel, 2022xxf, 2017htp, 2020lao, 1997ef, 2007ru, 2003jd, 2005kz, 2010ma.
- **2010bh:** solo una adquisición STIS G750M de 10 s.
- **2019oyw (GRB 190829A):** solo grismas IR (G102/G141), sin UV.
- **1998bw:** no hay IUE, que terminó en 1996.

## 3. Swift/UVOT (SOUSA)

**Cómo se armó la lista:**
- Fuentes de nombres:
  - las Ic-BL de `swift_sousa_lists/` (lista combinada 2026, BestList2024 y `sesn_targets.csv`; 58 nombres);
  - todos los nombres de `data/` del GitHub de SOUSA (árbol git, 581 objetos), cruzados con los tipos de `icbl_census/osc_catalog_min.json`.
- Caché: ya estaban en `catalog/objects/raw/swift_sousa/` PTF10qts, PTF11qcj, 2009bb, 2010ah, 2012ap, 2015ap, 2016coi, 2018gep y 2018cow. El 2026-12-18 bajé a la misma carpeta 2005da, 2006aj, 2007D, 2007I, 2007bg, 2010mb, PTF10iue y 2020adow (78 KB).

**Cómo leer la tabla:**
- Detecciones/épocas por filtro: "det/épocas" son las filas con magnitud y el total de filas.
- Las fases van desde la época más brillante en V de la propia curva SOUSA (calc.). Un `*` indica que esa época es la primera, así que el máximo real puede ser anterior.

| SN | z (lista SOUSA) | A_V MW (SOUSA) | UVW2 | UVM2 | UVW1 | Fases UV detectadas | Nota |
|---|---|---|---|---|---|---|---|
| SN2006aj | 0.033 | 0.391 | 55/61 | 40/51 | 36/41 | −9 a +13 d (W1) | GRB 060218: el UV temprano incluye emisión de enfriamiento del choque |
| SN2016coi | 0.003646 | 0.228 | 30/47 | 27/47 | 39/49 | −15 a +131 d | Ic-BL (Yamanaka+17); z < 0.01 |
| SN2018gep | 0.032 | — | 12/12 | 12/12 | 12/12 | −5 a +33 d | Rápida, peculiar |
| SN2020adow | 0.0075 (Srinivasaragavan+24) | — | 11/11 | 11/11 | 11/12 | −6 a +22 d | Ic-BL según arXiv:2408.14586 |
| SN2012ap | 0.012115 | 0.137 | 0/10 | 0/10 | 3/10 | −6 a −2 d | SOUSA la rotula Ic; Ic-BL en Milisavljevic+15 |
| SN2007D | 0.023146 | 0.899 | — | — | 2/2 | 0 a +1 d* | Solo 2 épocas, muy enrojecida |
| SN2007bg | 0.034 | 0.056 | 0/1 | 1/1 | 1/1 | 0 d* | 1 época |
| PTF10qts | 0.0907 | 0.078 | 1/1 | 1/1 | 1/1 | Sin V | 1 época, `.nosub` (sin restar el host) |
| SN2009bb | 0.009877 | 0.263 | 0/2 | 0/2 | 0/4 | — | Solo límites; SOUSA dice Ic, es Ic-BL (Pignata+11) |
| SN2010ah | 0.049 | — | 0/11 | 0/6 | 0/13 | — | Solo límites (también existe `uvotB22.1`, no bajado) |
| PTF11qcj | 0.0287 | 0.029 | 0/4 | 0/2 | 0/2 | — | Solo límites |
| SN2005da, SN2007I, SN2010mb (= PTF10iue) | | | 0 | 0 | 0 | — | Solo límites o sin UV |
| SN2018cow | | | | | | | Excluida: es un FBOT, no Ic-BL |
| SN2015ap | | | 4/11 | 4/11 | 8/11 | −8 a +10 d | Dudosa: Ib en la lista SOUSA; OSC también da Ib/c-BL. No contada |

**Recuento:**
- **8 Ic-BL con alguna detección UV de Swift.**
- **6 con UVM2:** 2006aj, 2016coi, 2018gep, 2020adow, 2007bg y PTF10qts.
- **4 con curva UV útil (≥ 10 épocas):** 2006aj, 2016coi, 2018gep y 2020adow.

En la lista SOUSA pero **sin curva reducida** en GitHub: 2014ad (11 obs.), 2014cp, 2016G, 2016P, 2020bvc y unas 40 Ic-BL de 2018–2025. Pritchard+14 no agrega objetos: sus SN-GRB son 2006aj y 2010ma, y la segunda no tiene archivo en SOUSA.

## 4. Total de Ic-BL con datos bajo 3300 Å en reposo

| Grupo | Objetos |
|---|---|
| HST, utilizables ya | 2002ap y 2014ad |
| HST, requieren extracción o reproceso | 2017iuk (G280) y 2003dh (STIS con rayos cósmicos; solo 2480–3300 Å) |
| Swift con detección UV | 2006aj, 2016coi, 2018gep, 2020adow, 2012ap, 2007D, 2007bg y PTF10qts |
| Otros (del plan, no verificados aquí) | 2005kr (SDSS u′); UVOT de 2017iuk en D'Elia+18, Tabla 3 |

- Únicos: **12** (HST + Swift), **13** con 2005kr.
- **Utilizables hoy sin reprocesar: 10.** Hay espectro UV de solo 2 objetos (2002ap y 2014ad).

## 5. Pendiente / no verificado

- Pedir Dessart+17 al autor (correo; no lo hice).
- Extraer el G230LB de 2002ap a +7.9 d desde los sx2. Extraer el G280 de 2017iuk: requiere los FLT, más de 1 GB.
- Fechas de máximo de la literatura para las Ic-BL de Swift (aquí se usó el máximo de la curva SOUSA). E(B−V) del huésped para las Swift: no buscada.
- Fotometría UVOT publicada pero no incluida en SOUSA (2014ad, 2017iuk, 2020bvc, 2016jca, 2022xxf): no revisada.
- No abrí la página de A&A de Dessart+17 (403) ni Zenodo 14454985 más allá de sus metadatos.
