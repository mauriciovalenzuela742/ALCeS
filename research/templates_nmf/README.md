# Base de templates y templates NMF para SNANA

Línea pedida por el profesor (2026-10-27). Es aditiva: los templates nuevos entrarán como modelos
nuevos en `pipeline/models.yaml` y no modifican los existentes ni el simulador.

- **Simular con el template de Ic-BL (r8u):** ver [USO_r8u.md](USO_r8u.md).
- **Plan:** documento "Plan: base de templates y templates NMF para SNANA" (Claude Docs).
- **Alcance actual:** solo supernovas.
- **Cómputo:** Leftraru vía SLURM; Kimal (cluster de ALeRCE en el NLHPC) cuando haya acceso.

## Decisiones del profesor (2026-11-12)
1. **NMF sobre curvas de luz**, no espectral.
2. La matriz V y los pesos de W·H van sobre una grilla **ln λ × t** en reposo. Se construye con un
   GP 2D por objeto: [gpimg](https://pypi.org/project/gpimg/) 0.2.0 (`nmf/gpgrid.py`).
3. **Distancia:** flujo de Hubble con z_CMB ≥ 0.01; debajo, solo distancias independientes
   (`assemble/distances.py`; las busca el agente 1).
4. **Sin corrección por extinción del host.**
5. **Alineación por la luminosidad máxima**, no por el fin del plateau. Se prueban tres
   definiciones: pseudo-bolométrica, banda en reposo de 5500 Å y por λ (`nmf/peak.py`).
6. Un objeto sirve para modelos con **fotometría o espectros**: nivel `modelo` de la viabilidad.
   Se prueban dos casos: A (espectros como fotometría sintética, `assemble/spec_synphot.py`) y
   B (solo fotometría).

### Prioridades (2026-11-13)
- **Datos con "o" lógico:** se usa la fotometría siempre y los espectros cuando existen (caso A como
  objetivo); no hace falta tener los dos.
- **Clases:** primero SNII, y como prioridad de catálogo **Ic-BL**. En ALCeS solo existe
  `V19_SNIcBL`, que sale de 6 SN (1998bw, 2002ap, 2006aj, 2007ru, 2009bb, 2012ap), y el
  clasificador confunde mucho esa clase. Muestra nueva: 94 Ic-BL de ZTF BTS con curvas g, r de
  ALeRCE (`assemble/build_ztf_icbl.py`), más las Ic-BL de CSP-I y CfA.
- **Uso final:** entrenar clasificadores y publicar los templates como modelos. Por eso se apunta a
  la mayor precisión posible (fotometría forzada en lugar de alertas, espectros, distancias).
- **Clases con pocos datos:** NMF sobre grillas teóricas, como **trabajo separado** (otro
  directorio y otras salidas), para mostrarlo sin mezclarlo con los templates observacionales:
  `research/templates_theory/`.

La exploración anterior (NMF por banda × bin de fase, solo forma, alineación por el fin del
plateau: `nmf/explore_*`, `assemble/fit_plateau_end.py`) queda como registro y queda superada
por estas decisiones.

## Entorno
`requirements.txt`. gpimg compila C (gcc o clang), así que en Windows sin compilador no se instala:
se usa NLHPC. Ahí el venv propio (`venv/`, ignorado por git) instala solo gpimg y pytest y lee
numpy, pandas, scipy, astropy y matplotlib del venv del simulador con un `.pth`, sin modificarlo,
para no gastar cuota en el home:
```
cd ~/AUTOSIM/research/templates_nmf
module load python/3.12.3-legacy-skylake
python -m venv venv
echo ~/AUTOSIM/exploration/lightcurvelynx/venv/lib/python3.12/site-packages \
    > venv/lib/python3.12/site-packages/zz_alces_sim_venv.pth
venv/bin/pip install --no-cache-dir gpimg==0.2.0 "pytest>=8"   # ~20 min en el login node
```
El módulo `python/3.12.3-legacy-skylake` se compiló con los compiladores de Intel, así que pip
compila gpimg con `icc` y las flags de ese Python (`-no-prec-div`, `-axCORE-AVX512`). `CC=gcc` no
sirve: gcc recibe igual esas flags de Intel y falla. La versión compilada con icc (2026-11-12) pasa
31 de 32 tests del propio gpimg. El que falla compara dos cálculos de la misma varianza con
`rtol=1e-13` y difiere en 2e-13 relativo, el efecto esperable de `-no-prec-div`. Es despreciable
para el NMF, que además no usa covarianzas entre pares.
Los tests que ajustan un GP se saltan si gpimg no está; en el CI (ubuntu) sí se instala.

## Agente 1: búsqueda de fuentes
- Definición: `agents/template-scout.md` (agente de IA). Como `.claude/` está en `.gitignore`, la
  copia versionada es esta; para usarlo como subagente de Claude Code, copiarla a `.claude/agents/`.
- Esquema de salida: `catalog/SCHEMA.md`. Validador: `catalog/validate_catalog.py`.
- Cada corrida escribe `catalog/parts/<grupo>.csv` más un `.md` con las búsquedas hechas.
  Después se unen con:
  ```
  python catalog/validate_catalog.py catalog/parts/*.csv --out catalog/sources.csv
  ```
- Las filas con `verified` distinto de `yes` necesitan revisión humana antes de usarse.
- **Distancias independientes:** para las SN con z_CMB < 0.01 de `assemble/out/lowz_targets.csv`
  (sección "Distancias independientes" de la definición del agente). Cada catálogo es una fuente
  con su script en `catalog/objects/scripts/`, y sus filas llevan `dist_method=independent`,
  `dist_mod_err` y `dist_ref`.

### Etapa 2: inventario por objeto e informe de viabilidad
- Esquema: `catalog/OBJECTS_SCHEMA.md`. Cada fuente tiene un script
  `catalog/objects/scripts/<source_id>.py` que descarga sus tablas públicas a
  `catalog/objects/raw/` (ignorado por git) y escribe `catalog/objects/parts/<source_id>.csv`.
- `catalog/viability.py` une las fuentes por nombre y posición y escribe `catalog/viability.md`.
  El nivel que decide qué entra a los templates es **`modelo`**: (`foto` o `espectro_solo`) y
  distancia usable. `foto` pide z espectroscópico, ≥3 bandas y ≥15 puntos; `espectro_solo`, z
  espectroscópico y ≥3 espectros. `completo` (con metalicidad) queda solo como dato.

## Agente 2: armado de datos
- `assemble/`: librería determinista. Ver `assemble/README.md`.
  - SNII de CSP-I (`build_csp_snii.py`): fotometría en AB corregida por la Vía Láctea, índice de
    espectros y metalicidad local.
  - SN despojadas de CSP-I (`build_csp_sesn.py`, 34) y de CfA (`build_cfa_sesn.py`, 64).
  - `distances.py`: z_CMB, módulo de distancia (flujo de Hubble o independiente) y el factor a
    L_nu. Escribe `out/distances.csv` y `out/lowz_targets.csv`.
  - `spec_synphot.py`: fotometría sintética uBgVri desde los espectros de Gutiérrez+17 (caso A).

## NMF
- `nmf/wnmf.py`: NMF con pesos, datos faltantes y ridge opcional.
- `nmf/gpgrid.py`: GP por objeto con gpimg, imagen en ln λ × t y pesos 1/var con máscara de
  soporte. `nmf/peak.py`: las tres alineaciones por el máximo.
- `nmf/run_grid.py`: grilla clase × alineación × caso (`slurm/run_grid.sbatch`);
  `nmf/compare_grid.py` arma `out/grid/<clase>/grid.md`. Ver `nmf/README.md`.

## Pendiente
- Primera grilla (k ≤ 6): `nmf/results/grid_2026-11-13_*.md`. k = 6 quedó en el borde: se repite
  con k ≤ 12. Elegir la configuración.
- Ic-BL: fotometría forzada (ZTF FPS en IRSA y ATLAS, ambos con cuenta) en vez de las detecciones
  de alertas, y espectros (Modjaz+16 públicos; WISeREP con cuenta) para el caso A. La fotometría
  de las 34 Ic-BL de (i)PTF de Taddia+19 (Bgriz) tampoco está en CDS: el paper dice que se
  publicó en WISeREP (fuente de arXiv:1811.09544, línea 376).
- Validación: la de celdas de la imagen GP daba χ² ≈ 0 en todo y no servía para elegir k
  (`nmf/results/grid_2026-11-13_*.md`). Desde el 2026-11-14 la grilla usa `nmf/photcv.py`, que
  valida contra la fotometría observada (objetos fuera para H, mitad de los puntos para W y la otra
  mitad para el χ²).
- Caso A de despojadas: armar los espectros de CfA (Modjaz+14).
- Exportación a SNANA (SIMSED) y validación con el simulador.
