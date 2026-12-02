# Parte `icbl_uvnir`: datos UV (1600-3200 Å) y NIR (9000-11 000 Å) de SN Ic-BL

Inventario hecho el 2026-12-02. Contiene 23 fuentes: 10 con `verified=yes`, 12 con `partial` y 1 con `no`.
Lo valida `validate_catalog.py` con OK. No repite filas que ya están en `stripped.csv`
(SOUSA, CSP-I, CfA, Shahbandeh+22, SNSEDextend).

## Búsquedas hechas

| Búsqueda | Qué salió |
|---|---|
| MAST `Mast.Caom.Filtered.Position` (radio 5", `dataproduct_type=spectrum`, colecciones HST/IUE/SWIFT) para 30 nombres | SN 2002ap: STIS FUV+NUV+óptico, programa 9114. SN 2014ad: no resolvió a tiempo (los STIS se confirmaron por WISeREP y el DOI de MAST). SN 2017iuk: WFC3/UVIS G280 (programa 15349). SN 2003dh: STIS G430L y ACS G800L (programa 9405). SN 2010bh: solo un G750M de 10 s (adquisición). Sin espectros: 1998bw, 2006aj, 2016jca, 2020bvc, 2016coi, 2012ap, 2013dx, 2009bb, 2018gep, 2003jd, 2003lw, 2007ru, 2022xxf, 2023pel, 2019oys, 2020lao |
| MAST, la misma consulta con colección JWST | SN 2025kg: NIRSpec PRISM 0.6-5.3 µm (programas 6133 y 12570). GRB 221009A: NIRSpec/MIRI (programas 2782 y 2784) |
| Formulario público de WISeREP (`/search/spectra`, sin key) con `type[]=Ic-BL` e instrumentos UV (HST/STIS, WFC3, IUE, UVOT grisma UV y V, GALEX) | Solo 2014ad (2 STIS) y 2002ap (1 STIS). Ningún grisma UVOT de Ic-BL |
| Lo mismo con instrumentos NIR (X-shooter, SOFI, GNIRS, F2, EMIR, SpeX, NIRSpec, MOSFIRE, NIRES, FIRE, ISAAC, LIRIS, NICS, etc.) | SN 2010bh (11 X-shooter), SN 2010ma (7 X-shooter). Con tipos Ic, Ib/c e Ic-pec: SN 2012bz (6 X-shooter) |
| WISeREP por nombre (24 Ic-BL y SN-GRB) | Muchos espectros no tienen el instrumento cargado, y 1998bw, 2006aj, 2012ap, 2013dx y 2012bz no están tipados como Ic-BL. Así salieron 3 SOFI de 1998bw, 1 FIRE de 2012ap y 2 SOFI de 2017iuk (públicos, sin publicar) |
| Web: «HST ultraviolet spectrum broad-lined Type Ic STIS» | Kwok+22 (2204.03716), SN 2014ad |
| Web: «SN 2020bvc ultraviolet spectrum HST», «SN 2002ap HST ultraviolet spectra», «GRB 171205A SN 2017iuk HST ultraviolet» | No hay espectros HST de esas SN fuera de 2002ap. Llevó a Rho+21 (2010.00662) |
| Web: «Swift UVOT ultraviolet grism spectrum GRB 060218 SN 2006aj» | No hay grisma de 2006aj; solo fotometría UVOT |
| Web: «Pritchard 2014 Swift UVOT …» | 1303.1190 |
| Web: «ultraviolet light curves stripped-envelope … Ic-BL» | Khakpash+24 (2405.01672) y el repo GPSNtempl |
| Web: «SN 2016coi near-infrared spectra Swift UVOT Terreran» | VizieR J/ApJ/883/147 |
| Web: «Bufano 2012 SN 2010bh X-shooter», «X-shooter spectra GRB supernova …», «SN 2010ma» | 1111.4527, 1702.04339, 1704.05401, 1508.00575, 1502.00630, 1105.0422 |
| Web: «near-infrared spectroscopy broad-lined Type Ic sample» | Shahbandeh+22 (ya registrado), SN 2025kg (2504.08889), SN 2026gzf (2606.10011) |
| Web: modelos («Dessart … Ic-BL CMFGEN», «Barnes 2018 … Sedona», «synthetic spectra broad-lined Ic … zenodo», «… JWST magnetar») | 1703.08932, 1708.02630, 1812.03749. Llevó a SN 2023adta (2406.05076) y GRB 250314A (2507.18784) |
| API de Zenodo: «Dessart supernova», «broad-lined Ic», «Ic-BL model», «GRB supernova model spectra» | No hay ninguna grilla pública de modelos Ic-BL |
| VizieR (espejo `vizier.idia.ac.za`, porque CDS no resolvía DNS) | Metadatos y tablas de J/ApJ/883/147 |

Verifiqué todos los arXiv citados en `arxiv.org/abs/<id>`. Un buscador asoció `1408.1404` a Milisavljevic+15, pero
ese ID es Shivvers+15 (SN 1998S). El correcto es `1408.1606`.

## Cuántas Ic-BL de Shahbandeh+22 (fila `csp2_sesn_nir_spectra`, ya existente)

En el Apéndice A (Tabla A1) figuran como Ic-BL LSQ13doo, OGLE-2014-SN-067 (reclasificada de Ic a Ic-BL), SN 2012ap,
SN 2014ad y SN 2014cp. SN 2013co pasó de Ic-BL a Ic. En total son **5 Ic-BL** con espectros NIR de 0.8 a 2.5 µm.
Están en `SESNe_NIR_reduced_data.tgz` (csp.obs.carnegiescience.edu/data).

## Fuentes descartadas o no incluidas

- **IUE**: dejó de operar en 1996, antes de todas las Ic-BL bien estudiadas (1997ef, 1998bw…). No aplica.
- **Grisma UV de Swift/UVOT**: no hay ninguno de Ic-BL en WISeREP ni en MAST/CAOM para los objetos consultados. El único
  grisma de SESN que apareció es de SN 2006jc (Ibn).
- **PTF12gzk** (Ben-Ami+12, HST/STIS): es una Ic energética, no una Ic-BL. Kwok+22 la usa como comparación.
- **SN 1994I** (HST/FOS): Ic normal.
- **GRB 221009A** (JWST NIRSpec/MIRI, públicos en MAST): la componente de SN es débil o discutida. No sirve de template.
- **GRB 250314A a z≈7.3** (Levan+25, 2507.18784): solo fotometría NIRCam con mezcla de host y SN.
- **SN 2026gzf/EP260321a** (2606.10011): el resumen no menciona UV ni NIR. Según un fragmento de búsqueda, tiene un espectro
  FIRE cerca de 1 µm, pero no lo confirmé. Queda pendiente.
- **Dessart 2019, magnetar SLSN-Ic** (1812.03749): son SLSN, no Ic-BL.
- **SNSEDextend** (Pierel+18, ya en el catálogo): el árbol del repo trae solo `Ic_aveSpec.dat` y `IcColors.dat`, no un
  template Ic-BL, y es una extrapolación basada en colores, no datos nuevos.
- **XS-GRB** (Selsing+19, 1802.07727): son espectros de afterglow y casi no tienen SN.
- **Cano+17 por separado**: lo junté con Ashall+19 en la fila `ashall19_cano17_sn2016jca`.
- **SN 2002ap NIR** (Gerardy+, solo en abstract AAS): no encontré datos descargables.

## Pendiente

- MAST, al final: 1997ef, 2010ah, 2010ay y 2023lcr no tienen espectros. PTF12gzk tiene STIS G230L/G430L/G750L de MJD 56145.8 a 56154.9 (programa 12530), pero es una Ic energética, no una Ic-BL, así que queda descartada.
- Los STIS de 2014ad se confirmaron por WISeREP y el DOI de MAST, pero no por la consulta CAOM.
- Signo de la fase del STIS de 2002ap: Chornock+13 dice +4 d y el archivo de WISeREP es del 2002-02-01, o sea −4 d según Foley+03.
- G280 de 2017iuk: no se encontró paper. Hay que confirmar la calidad antes de usarlo (grisma sin rendija y host brillante).
- GRBspec (`grbspec.eu`) no abrió por el certificado TLS. Hay que confirmar si los X-shooter de 2017iuk se pueden bajar sin cuenta.
- OSF `apq3d` (fotometría de 2017iuk): la API no devolvió el proyecto.
- UVOT de SN 2020bvc (Ho+20) y de SN 2018gep (Ho+19): no revisé si tienen tablas legibles por máquina. Probablemente
  ya están en SOUSA.
- Archivo ESO: los X-shooter de 2016jca y 2017iuk deberían estar como raw y, quizás, como Phase 3. No lo consulté.
- SN 2026gzf (2606.10011): confirmar el espectro FIRE cerca de 1 µm.
