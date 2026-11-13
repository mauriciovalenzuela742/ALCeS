# distances.csv: catálogos de distancias independientes (SN con z_CMB < 0.01)

Decisión del profesor del 2026-11-12: con z_CMB < 0.01, una SN solo entra si su host tiene una
distancia independiente del redshift. Estos catálogos no traen curvas de luz. `data_type=photometry`
está puesto solo porque el esquema no tiene un valor para distancias; convendría agregar uno.

## Búsquedas y verificación
- Cosmicflows-4: VizieR J/ApJ/944/94 (metadatos y tablas en el espejo vizier.idia.ac.za; CDS no
  respondió). Paper arXiv:2209.11238: el título coincide y se leyó la descripción de la Tabla 2 en la
  versión HTML.
- Cosmicflows-3: VizieR J/AJ/152/50. Paper arXiv:1605.01765: el título coincide y los códigos de
  `r_Dist` salen del fuente LaTeX.
- NED-D: página https://ned.ipac.caltech.edu/Library/Distances/ (versión 17.1.0) y páginas
  `nDistance` por galaxia. Primero se probó arXiv:1612.03520 y resultó ser **otro paper** (de
  aceleradores de plasma). El correcto, encontrado con la búsqueda "Steer 2017 Redshift-independent
  Distances in the NASA/IPAC Extragalactic Database arXiv", es arXiv:1612.09263, con el título
  verificado.
- Resolución de nombres: HyperLEDA (atlas.obs-hp.fr) da el PGC. NED ObjectLookup funciona, pero no
  da el PGC. Sesame y SIMBAD de CDS no respondieron.

## Descartadas
- Las distancias por SN II (CF4 `DMsnII`, NED-D "SNII optical/radio"), porque suelen ser la misma SN
  y no están en la lista del profesor.
- El plano fundamental (CF4 `DMfp`, CF3 F/P), por la misma razón.
- El Tully-Fisher de NED-D, que mezcla escalas de H0 de 50 a 103.
- Las compilaciones de SH0ES (Riess+22), CCHP y EDD TRGB (Anand+21) no se consultaron por separado.
  Las Cefeidas de CF4 usan Riess et al. como compilación de referencia, el TRGB de CF4 se mide con
  datos del archivo HST y el procedimiento de los autores (paper). Para estos hosts, NED-D no agregó
  ninguna medición directa que CF4 no tuviera, salvo en NGC 1637 y NGC 4945 (esta última ya está
  cubierta por CF3).

## Pendiente
- 9 SN sin distancia: 2002gw y 2008ho (NGC 922), 2007od (UGC 12846), 2008in (NGC 4303), 2005aw
  (IC 4837A), 2009dt (IC 5169), 2004ao (UGC 10862), 2005kl (NGC 4369) y 2006jc (UGC 4904). Los
  motivos están en `objects/scripts/*_hosts.md`.
- Las escalas de H0 no coinciden: CF4 equivale a H0 ≈ 74.6 y el flujo de Hubble de `distances.py`
  usa H0 = 70 (≈ 0.14 mag).
