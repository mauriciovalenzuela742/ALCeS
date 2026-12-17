# Censo DES-SN5YR (tarea A1, 2026-12-17)

Inventario de lo que publica el programa de supernovas de DES (2013–2018) para:

- **T1:** simular DES con SNANA como Vincenzi+21 y comparar con CC;
- **T2:** colores griz de Ic-BL de DES a z ~ 0.1–0.5.

Las filas nuevas en `catalog/sources.csv` son `des_sn5yr_photometry`, `des_sn5yr_simulations`, `sndata_root_2026`, `vincenzi21_des_cc` y `ozdes_dr2`. La lista por objeto está en `des_cc_spec.csv` y la escribe `build_des_cc_spec.py`.

## Puertas de decisión

| Puerta | Criterio | Resultado | Veredicto |
|---|---|---|---|
| **T2** | ≥ 3 Ic-BL espectroscópicas con fotometría en ≥ 2 bandas cerca del pico | **0 Ic-BL** en la liberación, en las ATel/Rochester, en OSC y en TNS | **No pasa.** T2 se reduce a un caso de estudio, y hoy ni siquiera hay un objeto DES para ese caso (ver abajo). |
| **T1** | ≥ 30 CC espectroscópicas con fotometría → modo `spec`; si no, `all` | **61** CC con tipo firme (II 44, IIb 5, Ib 1, Ic 4, Ibc 7) y **82** si se cuentan los tipos con "?" (II? 16, IIn? 1, Ibc? 4). Todas tienen curva SMP griz. | **Pasa: modo `spec`**, con las advertencias de abajo. |

### Advertencias para T1 en modo `spec`

- **Las despojadas son pocas.** Sin "?", la muestra tiene 12 Ib/Ic/Ibc y 5 IIb; con "?" suma 4 Ibc más. Las II dominan la muestra.
- **Falta modelar la selección espectroscópica.** La muestra espectroscópica no tiene una selección modelada:
  - las simulaciones oficiales de DES-SN5YR usan `SEARCHEFF_SPEC_FILE: ZERO` y modelan solo la eficiencia de z del huésped (`SEARCHEFF_zHOST_DES-SN5YR.DAT`);
  - Vincenzi+21 compara con la muestra **fotométrica** (2553 SNe con cortes SALT2 laxos), no con las CC espectroscópicas.

  Para usar el modo `spec`, T1 necesita su propia eficiencia de clasificación espectroscópica (por ejemplo, en función de la magnitud en el pico), o bien comparar las dos muestras.
- **"Cerca del pico" no está verificado por objeto.** El PHOT pesa 66 MB, por encima del límite de 50 MB de esta tarea, así que no se bajó. Lo que sí está comprobado: en el HEAD, `NOBS` va de 64 a 206 en las CC (239 en la SNI), y DES observa griz en cada visita. Eso hace muy probable la cobertura en varias bandas cerca del pico, pero A2 debe comprobarlo.

### Sobre las Ic-BL (T2)

- **Liberación.** La tabla SNTYPE de la liberación no tiene código Ic-BL. En los datos no aparece el código 35, que en las simulaciones corresponde a Ic-BL. Las despojadas de los datos están como:
  - SNIc (33): 4 objetos;
  - SNIbc (39): 7;
  - SNIbc? (139): 4;
  - SNIb (32): 1;
  - SNI (5): 1.
- **ATel/Rochester.** La caché Rochester del censo de Ic-BL contiene 520 nombres DES1x. Sus tipos son Ia, II, IIb, Ib, Ib/c, Ic, SLSN y "unk"; ninguno es Ic-BL.
- **OSC.** De las 447 entradas DES1x, ninguna es Ic-BL.
- **TNS.** La búsqueda con `objtype=SN Ic-BL` y `internal_name=DES` dio 0 filas. Casi ninguna SN de DES está en TNS con nombre DES: DES las reportaba por ATel.
- **WISeREP.** La búsqueda web pide captcha y la API requiere una clave personal; no se usó (regla 6).
- **Literatura.** Las búsquedas web no encontraron ningún artículo de DES sobre Ic-BL.
- **Candidatas a revisar a mano**, si se quiere un caso de estudio: las 4 SNIc y las 7 SNIbc. Sus espectros (OzDES DR2, ATel) podrían mostrar líneas anchas que la clasificación rápida no marcó. Con z ≤ 0.23 caen en el rango de T2 las SNIc DES13C2bxd (z = 0.040), DES13C1feu (0.060), DES13C3absw (0.070; Rochester la da como Ia) y DES14E2ag (0.227).

## Fuentes y URLs

### 1. Liberación DES-SN5YR (Sánchez+24, arXiv:2406.05046, ApJ 975, 5)

- **Repositorio:** https://github.com/des-science/DES-SN5YR.
  - El README dice que la versión de GitHub (DES-Dovekie, Popovic+26, arXiv:2511.07517) reemplaza a la de Vincenzi+24.
  - Zenodo, v1.2 (1.53 GB, CC-BY-4.0): https://doi.org/10.5281/zenodo.12720778.
  - Documentación: https://des-sn-dr.readthedocs.io.
- **Fotometría:** `0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz` (3.2 MB) y `..._PHOT.FITS.gz` (66 MB).
  - Formato **SNANA FITS** (HEAD + PHOT con punteros `PTROBS_MIN/MAX`), no `.DAT`.
  - `mag = 27.5 − 2.5 log10(FLUXCAL)`; `MWEBV` está en la cabecera.
  - Desde 2025-04, las bandas se llaman `DES-g`, `DES-r`, `DES-i` y `DES-z`.
- **Cobertura:** **todos los transientes** con SMP de calidad, 19706 según el README y el paper (de 31636 curvas DIFFIMG; las DIFFIMG no están en GitHub). No es solo la muestra Ia.
  - Tipos espectroscópicos en el HEAD, contados el 2026-12-17: 0 = 19138; Ia 353; Ia? 59; Ia-pec 1; SNI 1; IIb 5; II 44; IIn? 1; II? 16; Ib 1; Ic 4; Ibc 7; Ibc? 4; SLSN-I 15; SLSN-I? 3; SLSN-II 1; AGN 49; AGN? 1; TDE 1; M-Star 2.
  - **Discrepancia:** el README de la liberación da SNIbc = 39 y no lista el código 101 (Ia?). El HEAD tiene 7 SNIbc y 59 Ia?, y sus conteos suman 19706.
- **Redshift:**
  - `REDSHIFT_HELIO` es el z espectroscópico si existe; si no, el fotométrico.
  - `HOSTGAL_SPECZ > 0` en 8201 eventos; el README dice `NEVT_HOSTGAL_SPECZ = 8302` (no se aclaró la diferencia). Las z espectroscópicas de huésped vienen de OzDES y otros catálogos.
  - En las 102 SN no-Ia tipificadas, `REDSHIFT_HELIO = HOSTGAL_SPECZ` en 101 casos. La excepción es DES15C3oeb (SNID 1343756, z = 0.3265), que no tiene `HOSTGAL_SPECZ`; su z probablemente sale del espectro de la SN (no verificado).
  - Hay propiedades del huésped (logM, logSFR, color, mags) pero no metalicidad.
- **Nombres:** `NAME_IAUC` y `NAME_TRANSIENT` son `UNKNOWN` en todos los eventos. El script cruza por posición (2") con Rochester; 87 de las 102 filas quedan con nombre DES.
  - Las demás se llaman `DES5YR-<SNID>`. Por ejemplo, SNID 1300640 = DES14X2fna, que en Rochester figura con nombre principal CSS141005:022316-070520.
  - El `SNID` siempre está en `ref`.
- **Conflictos de tipo con Rochester:**
  - DES13C3absw: DES la da como Ic y Rochester como Ia (vía NED).
  - DES14X2byo: DES la da como SLSN-I y Rochester como Ia (ATel 6635).
- **No sirve para CC:** `3_CLASSIFICATION/DES_classification.csv` y `DES5YR_SALT3_LCFIT.LCPLOT.gz` solo cubren las 1635 Ia de cosmología.

### 2. Productos de simulación

- **Mocks:** `1_SIMULATIONS/SNnonIa_SIMULATIONS/` tiene 25 mocks no-Ia en SNANA FITS (en Git LFS: los `.FITS.gz` de GitHub son punteros de 130 bytes), más `.DUMP` y `.README`. Usan plantillas V19.
- **Inputs:** `7_PIPPIN_FILES/` contiene `D5yr_sim_nominal.yml`, `D5yr_anchors_sim.yml` y `base_files/sim/*.input`. Los más relevantes:
  - `sim_des5yr_survey.input`:
    - `SIMLIB_FILE: $SNDATA_ROOT/simlib/DES/DES-SN5YR_DES.SIMLIB`;
    - `HOSTLIB_FILE: .../DES-SN5YR_DES.HOSTLIB`;
    - `SEARCHEFF_PIPELINE_EFF_FILE: $SNDATA_ROOT/models/searcheff/SEARCHEFF_PIPELINE_DES.DAT` y `..._LOGIC.DAT`;
    - `SEARCHEFF_zHOST_FILE: .../SEARCHEFF_zHOST_DES-SN5YR.DAT`;
    - `SEARCHEFF_SPEC_FILE: ZERO`;
    - `FLUXERRMODEL_FILE`, `KCOR_FILE: kcor/DES/DES-SN5YR/calib_DES-SN5YR_DES.fits.gz`;
    - `GENRANGE_REDSHIFT 0.05 1.3`, `SOLID_ANGLE 0.0082`, `GENRANGE_PEAKMJD 56535 58178`;
    - `APPLY_SEARCHEFF_OPT 5` y cortes `CUTWIN_*`.
  - `sim_ibc_v19_li11revised_nodust.input` y `sim_ii_v19_li11revised_nodust.input` (M. Vincenzi, 2020-07):
    - `GENMODEL NON1ASED.V19_CC_noHostXT`;
    - `DNDZ MD14` (2.4e-5 para Ibc, 5.6e-5 para II);
    - LF de Li+11 revisada, fracciones de Shivvers+17, `WGTMAP` de huésped por clase;
    - pesos y `MAGOFF/MAGSMEAR` por plantilla. Ic-BL: 6 plantillas, WGT 0.001835 cada una, `MAGSMEAR` 0.78.
  - En la práctica, estos son los inputs de Vincenzi+21.
- **Vincenzi+21 (arXiv:2012.07180, MNRAS 505, 2819):**
  - Su "Data availability" apunta a https://github.com/maria-vincenzi/DES_CC_simulations, pero ese repositorio **solo tiene un README de 86 bytes**: no contiene los inputs ni los conteos por bin de las Figs. 7, 8, 9 y 13.
  - La eficiencia de z del huésped se describe como función de r, g − r y año, separada para campos shallow y deep.
- **SNDATA_ROOT:** los archivos auxiliares (SIMLIB, HOSTLIB, SEARCHEFF, NON1ASED, kcor) están en SNDATA_ROOT, no en el repositorio de DES.
  - El repositorio de DES cita https://zenodo.org/records/4015340 (2020), que es anterior a DES-SN5YR.
  - La versión más reciente encontrada es **https://zenodo.org/records/19503606** (SNDATA_ROOT_2026-04-10.tar.gz, 1.97 GB, CC-BY-4.0). Hay una intermedia en https://zenodo.org/records/4015325/latest (2025-11-12), cuya nota menciona la actualización DES-Dovekie.
  - Al listar los primeros 50 MB del tarball de 2026 se encontraron `filters/DES/DES-SN5YR_DECam/`, `filters/DES/DES-SN3YR_DECam/`, `filters/DES/20130322/` y `kcor/Dovekie/calib_DES-SN5YR_*`.
  - **No se pudo confirmar** que el tarball contenga `simlib/DES/DES-SN5YR_DES.SIMLIB`, `models/searcheff/SEARCHEFF_*` ni `NON1ASED.V19_CC_noHostXT`: quedaban fuera de esos 50 MB. Conviene buscarlos en `$SNDATA_ROOT` del cluster si ya está instalado.

### 3. CC espectroscópicas (`des_cc_spec.csv`)

- **Contenido:** 102 filas, todas las SN no-Ia con tipo espectroscópico en el HEAD público: CC 82, SNI 1 y SLSN 19. Se incluyen las SLSN y la SNI, marcadas en `type_spec`, para que T1 decida si las usa.
- **Columnas:**
  - `z_src`: `host_specz` en 101 filas.
  - `has_phot`: `yes` en todas (curva SMP en el PHOT).
  - `ref`: el SNID y, si existe, el tipo y la ATel en Rochester.
- **Es pública la lista completa** de tipos espectroscópicos de la liberación. Quedan fuera las SN clasificadas fuera de la muestra SMP: unos 570 transientes confirmados según Vincenzi+21, frente a 568 tipificados en el HEAD.

### 4. Bandas DECam griz

- **SNANA:** `$SNDATA_ROOT/filters/DES/DES-SN5YR_DECam/DECam_{g,r,i,z,Y}.dat`, confirmado en el tarball de 2026. Son las que usa la calibración de DES-SN5YR, la opción recomendada para T2.
- **SVO:** `CTIO/DECam.{g,r,i,z,Y}`, más las variantes `_filter` y `_old`: https://svo2.cab.inta-csic.es/theory/fps/fps.php?Facility=CTIO&Instrument=DECam. No se comparó con las de SNANA.
- **Pendiente:** no se revisó la curva estándar de DES DR1/DR2 en NOIRLab.

## Búsquedas hechas

| Búsqueda | Resultado |
|---|---|
| GitHub API `des-science/DES-SN5YR` (README, 0_DATA, 1_SIMULATIONS, 3_CLASSIFICATION, 7_PIPPIN_FILES) | Fuente principal; descrita arriba. |
| HEAD FITS (3.2 MB, en caché `catalog/objects/raw/des_sn5yr/`, ignorada por git) | Conteos SNTYPE, columnas, z. |
| `LCPLOT.gz` (7.4 MB, scratchpad, ya borrado) | Solo las 1635 Ia: descartado. |
| Zenodo API 4015340, 4015325, 12655677, 19503606, 12720778 (+ vista previa del zip) | Versiones de SNDATA_ROOT; el zip de DES no trae SIMLIB. |
| `curl -r 0-50MB` del tarball SNDATA_ROOT 2026 + `tar tz` | 4361 rutas; confirma los filtros DES. |
| arXiv abs/HTML 2012.07180, 2406.05046, 2006.00449; API arXiv para 2401.02945, 2401.02929, 1811.02379, 2511.07517 | Títulos verificados. |
| GitHub `maria-vincenzi/DES_CC_simulations` | Vacío (solo un README). |
| Cachés OSC y Rochester del censo de Ic-BL | 447 y 520 objetos DES; ninguno Ic-BL. |
| TNS, búsqueda CSV: `objtype=7` (Ic-BL) + `internal_name=DES`; conos en los campos C y E | 0 Ic-BL; TNS casi no tiene SN de DES; respondió 429 en los campos S y X. |
| WISeREP, búsqueda web | Pide captcha; no se usó la API (clave personal). |
| WebSearch: "Dark Energy Survey broad-lined Ic", "OzDES ... Ic-BL ATel", "DES Type Ic-BL deep fields" | Nada específico de Ic-BL de DES. |
| Docs OzDES DR2 (datacentral) | Lista tipos de algunos transientes; sin conteo. |

## No verificado / pendiente

1. **Cobertura en ≥ 2 bandas cerca del pico** para cada CC: requiere el PHOT de 66 MB; queda para A2.
2. **Archivos auxiliares en SNDATA_ROOT 2026:** no se confirmó que estén `DES-SN5YR_DES.SIMLIB`, `SEARCHEFF_PIPELINE_DES.DAT`, `SEARCHEFF_zHOST_DES-SN5YR.DAT` ni `NON1ASED.V19_CC_noHostXT`. Hay que revisar el `$SNDATA_ROOT` del cluster o bajar el tarball de 1.97 GB.
3. **Espectros de las SNIc/SNIbc** (OzDES DR2, ATel): ver si alguna tiene líneas anchas (Ic-BL). Tampoco se revisó si la descarga de OzDES pide login.
4. **Diferencias con el README de la liberación:** `HOSTGAL_SPECZ` 8201 frente a 8302, y SNIbc 7 frente a 39.
5. **Dos conflictos de tipo con Rochester** (DES13C3absw, DES14X2byo) y 15 filas sin nombre DES.
6. **Conteos de la muestra fotométrica de Vincenzi+21** (Figs. 7–9, 13): prometidos pero no publicados en el repositorio.
