# cosmicflows3_hosts

Respaldo de `cosmicflows4_hosts` para las SN cercanas cuyo host no tiene una distancia útil en CF4.

## Datos
- Cosmicflows-3, Tully+16, arXiv:1605.01765 (título verificado). VizieR J/AJ/152/50/table3, una
  fila por galaxia, descargada por PGC desde el espejo `vizier.idia.ac.za`.
- Columnas usadas: `DM` (media ponderada de las fuentes de la galaxia), `e_DM` y `r_Dist`. Los
  códigos de `r_Dist` vienen de la descripción de la Tabla 4 en el fuente LaTeX del paper
  (`new.ms.tex`): C Cefeidas, T TRGB de HST, L TRGB de la literatura, M misceláneas de alta
  calidad (RR Lyrae, HB, binaria eclipsante, maser), S SBF, N SN Ia, H TF óptico (CF2), I TF
  Spitzer 3.6 µm, F FP (ENEAR/EFAR/SMAC) y P FP de 6dFGS.

## Regla
- Solo SN sin fila en `objects/parts/cosmicflows4_hosts.csv`. Hay que correr antes
  `cosmicflows4_hosts.py`.
- Se acepta `DM` si `r_Dist` no tiene F ni P (plano fundamental).
- Nivel: 1 si hay C, T, L o M; 2 si hay S o N; 3 si solo H o I. Queda en `notes` y lo usa
  `ned_d_hosts.py`.

## Resultado (2 SN)
- 2005af, NGC 4945 (PGC 45279): 27.85 ± 0.16, con códigos T, L y H. Δμ con el flujo de Hubble es
  −2.46: la galaxia está en el grupo de Centaurus A (~3.7 Mpc) y v_CMB ≈ 800 km/s no sirve.
  NED-D da TRGB 27.63 a 27.90, lo que confirma la galaxia.
- 2004gk, IC 3311 (PGC 40530): 31.57 ± 0.30, con códigos H e I (Tully-Fisher). Δμ es +4.19: es una
  galaxia de Virgo con v_hel = −139 km/s, así que el redshift no indica la distancia. El TF de NED-D
  (31.38 a 31.64) es coherente.
- Sin fila: NGC 2223 (1993K) solo tiene P. NGC 2082, NGC 4900, NGC 922, NGC 772, UGC 12846,
  NGC 4303, IC 4837A, IC 5169, UGC 10862, NGC 4369 y UGC 4904 no están en CF3.

## Pendiente
- La DM de CF3 mezcla métodos (en NGC 4945, TRGB con TF). No se puede separar desde `table3`.
