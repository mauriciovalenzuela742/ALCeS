# cosmicflows4_hosts

Distancias independientes del redshift para las SN de las muestras de templates (csp_snii,
csp_sesn, cfa_sesn) con z_CMB < 0.01. Decisión del profesor del 2026-11-12.

## Datos
- Cosmicflows-4, Tully+23, arXiv:2209.11238 (título verificado en arxiv.org/abs). VizieR
  J/ApJ/944/94: `table2` (55877 galaxias) y `groups` (38053 grupos). CDS (`vizier.cds.unistra.fr`,
  `cdsarc`) no respondió el 2026-11-12. Las tablas salen del espejo `vizier.idia.ac.za` (asu-tsv).
  El ReadMe de CDS no estaba accesible; las definiciones vienen del paper (versión HTML de arXiv).
  - Columnas 6-13 de la Tabla 2: "Distance moduli and uncertainties of the following
    methodologies after registration to a common scale with the MCMC analysis"; la tabla está "on
    the absolute scaling established by the combined TRGB, CPLR, and MASER calibrators".
  - Las distancias de CF4 son compatibles con H0 = 74.6 (abstract). **Las distancias por flujo de
    Hubble de `distances.py` usan H0 = 70**, así que los dos conjuntos difieren en promedio en
    5 log10(74.6/70) ≈ 0.14 mag. No se corrige nada aquí: el ajuste le toca a quien arme los templates.
- Objetivos y galaxias: `_lowz_hosts.py`. Toma las muestras de `assemble/out/*/sample.csv` y calcula
  z_CMB con las mismas funciones de `distances.py`, sin contar las filas de estas fuentes de
  distancias. La galaxia sale del paper de cada muestra: Gutiérrez+17 table_info.tex,
  Stritzinger+18 J/A+A/609/A134/table1 y Bianco+14 J/ApJS/213/19/snsample (columna LEDAname). El PGC
  sale de HyperLEDA (espejo `atlas.obs-hp.fr`, `fG.cgi`). El cruce con CF4 se hace por PGC, no por
  posición.
- Objetivos: 59 filas (muestra, SN), 56 SN distintas. Son las 48 de `lowz_targets.csv` más 11 SNe II
  que ya tenían distancia de Galbany+16 sin error (1986L, 1992ba, 1993K, 1999br, 1999em, 2002gd,
  2003B, 2003gd, 2003hl, 2003hn, 2003iq). Las 59 tienen host y PGC.

## Regla de elección (implementada en el script)
1. Nivel 1, medición directa: Cefeidas, TRGB y maser. Nivel 2: SBF y SN Ia. Nivel 3: Tully-Fisher.
   Se usa el mejor nivel disponible y, dentro de él, el valor de menor error.
2. No se usan `DMsnII` (puede ser la misma SN), `DMfp` (plano fundamental, que no está en la lista
   del profesor) ni `DM` (combinación de todos los métodos, que incluye los anteriores).
3. Si sale Tully-Fisher y el grupo CF4 de la galaxia (Ngal >= 2) tiene un `DMzp` que difiere en
   más de 3σ (σ = errores sumados en cuadratura), se usa el `DMzp` del grupo. Solo pasa con NGC 1058
   (SN 2007gr): su TF da 26.845 ± 0.39, contra 29.621 ± 0.148 del grupo de NGC 1023. Es una galaxia
   casi de frente. Además, las distancias de NED-D por SN II y la de Tully-Fisher de Pierce 1994
   dan 29.9 a 30.4, así que el TF de CF4 queda descartado.
4. Si la galaxia no tiene ninguno de esos métodos, no hay fila.
5. Si una SN está en dos muestras (CSP y CfA), queda una sola fila.

En `notes`: el host, su PGC, el nivel (`nivel=N`, que lee `ned_d_hosts.py`), mu − mu_Hubble
(H0 = 70) y los otros métodos de CF4 para esa galaxia.

## Resultado
38 SN con fila: 6 con Cefeidas, 3 con TRGB, 2 con SBF, 1 con SN Ia, 25 con Tully-Fisher y 1 con
el grupo. Sin fila:
- No están en `table2`: NGC 2082 (1992ba), NGC 4900 (1999br), NGC 922 (2002gw, 2008ho), NGC 4945
  (2005af), NGC 4303 (2008in), IC 4837A (2005aw), IC 5169 (2009dt), UGC 10862 (2004ao),
  IC 3311 (2004gk), NGC 4369 (2005kl) y UGC 4904 (2006jc).
- Están, pero solo con SN II o FP: NGC 2223 (1993K), NGC 772 (2003hl, 2003iq) y UGC 12846 (2007od,
  cuya distancia SN II en CF4 viene de la propia 2007od).

## Comprobación contra el flujo de Hubble (|Δμ| > 1 mag)
En todos estos casos se revisó la galaxia: el PGC de HyperLEDA coincide con el host del paper y con
la galaxia de CF4.
- 2003gd y 2002ap, M74 = NGC 628 (TRGB 29.90): +1.34. La galaxia tiene v_CMB ≈ 360 km/s y domina
  la velocidad peculiar.
- 2007gr, NGC 1058 (grupo de NGC 1023, 29.62): +1.36. v_CMB ≈ 315 km/s.
- 2008ax, NGC 4490 (TRGB 29.20): −1.25. v_CMB ≈ 860 km/s.
- 2007it, NGC 5530 (TF 30.365 ± 0.40): −1.16. Solo hay TF; la fila se acepta y se deja marcada.
- 1999em, NGC 1637 (TF 31.135): +1.22. La reemplaza el valor de Cefeidas de NED-D, 30.40 ± 0.07.
- 2009N, NGC 4487 (TF 30.495 ± 0.50): −0.99, en el límite.

## Pendiente
- Es Tully-Fisher (σ ≈ 0.4 mag) en 25 de 38 SN. Para templates de luminosidad eso es la mayor
  fuente de error a z < 0.01.
- Escala de H0: ver la nota de arriba (≈ 0.14 mag entre CF4 y las distancias por flujo de Hubble con
  H0 = 70).
