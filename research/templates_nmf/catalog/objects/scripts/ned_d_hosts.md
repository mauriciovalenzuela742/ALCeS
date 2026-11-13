# ned_d_hosts

Distancias directas de NED-D para las SN cercanas, cuando dan un nivel mejor que Cosmicflows.

## Datos
- NED-D, Steer+17, AJ 153, 37 (arXiv:1612.09263, título verificado). Versión 17.1.0 (mayo 2020):
  272573 distancias de 147363 galaxias, según https://ned.ipac.caltech.edu/Library/Distances/.
  Los valores están "as published", sin homogeneizar (H0 y módulo de la LMC distintos).
- Acceso: una página por galaxia, `https://ned.ipac.caltech.edu/cgi-bin/nDistance?name=<host>`, en
  HTML y sin cuenta. Se lee la tabla "Individually Referenced Moduli and Distances". También existe
  un CSV maestro (`/Archive/Distances/NED30.5.1-D-17.1.2-20200415.csv`), que no se bajó.
- Métodos que aparecen para estos hosts: Brightest Stars, CMD, CO ring diameter, Cepheids, FP,
  Faber-Jackson, GCLF, Grav. Stability Gas. Disk, IRAS, PNLF, Ring Diameter, SBF, SNII optical,
  SNII radio, SNIa, Sosies, Statistical, TRGB, Tertiary, Tully est y Tully-Fisher.

## Regla
1. Nivel 1: Cepheids, TRGB y Maser/Masers. Nivel 2: SBF, PNLF y SNIa. No se usa nada más:
   - Tully-Fisher no, porque en NED-D mezcla relaciones de los 80 escaladas a H0 = 50–103 (para TF
     están CF4 y CF3).
   - SN II tampoco, porque suele ser la propia SN y no está en la lista del profesor.
2. Se toma el mejor nivel con al menos una medición. mu es la mediana de los módulos de ese nivel.
   El error es el máximo entre la mediana de los errores publicados y la desviación estándar de los
   módulos (esta última solo si hay 2 o más).
3. Hay fila solo si NED-D da un nivel menor (mejor) que la fila de Cosmicflows de esa SN, o si no hay
   fila de Cosmicflows. A igual nivel gana Cosmicflows, que tiene una escala homogénea. Hay que
   correr antes `cosmicflows4_hosts.py` y `cosmicflows3_hosts.py`.

## Resultado (1 SN)
- 1999em, NGC 1637: Cepheids, mediana de 3 (2003ApJ...594..247L, 2006ApJS..165..108S,
  2008A&ARv..15..289T), 30.40 ± 0.07. Reemplaza el TF de CF4, 31.135 ± 0.39, que daba +1.22 mag
  contra el flujo de Hubble. Con este valor quedan +0.49.
- NED-D también tiene nivel 1 o 2 para M74, NGC 1448, NGC 1559, NGC 3147, NGC 4038, NGC 4490,
  NGC 4579, NGC 4945, NGC 6861 y NGC 7793. Cosmicflows ya da igual o mejor nivel, así que no hay
  fila. Las medianas de NED-D (impresas por el script) coinciden con CF4 dentro de ~0.2 mag. NGC 1559
  es la excepción: SNIa 31.72 contra Cefeidas de CF4 31.49.
- Las demás galaxias no tienen métodos de nivel 1 o 2 en NED-D.

## Pendiente
- Para IC 4837A (2005aw), NED-D solo tiene TF de Theureau+07 en J/H/K (32.25–32.36 ± 0.46) y de
  Karachentsev (H0 = 75). Para IC 5169 (2009dt), UGC 10862 (2004ao) y NGC 4369 (2005kl) solo hay TF
  antiguos sin error o escalados a H0. No se usan, por la regla 1.
