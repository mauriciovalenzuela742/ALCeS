# Simular con el template NMF de Ic-BL (r8u)

`NMF_IcBL_r8u` es la biblioteca del artículo de Ic-BL: 118 SED `NON1ASED`, con pesos 1/V_max,
UV empírico bajo 3300 Å y sin extinción del huésped. Reemplaza directamente a `V19_SNIcBL`: tiene
la misma tasa y el mismo `SNTYPE` 35.

Los SED no están en el repo. Se bajan del release de GitHub
**`templates-nmf-icbl-r8u`**, archivo `ALCES_NMF_IcBL_r8u.tar.gz` (35 MB).

## 1. Instalar la biblioteca (una vez)

```bash
gh release download templates-nmf-icbl-r8u -R mauriciovalenzuela742/ALCeS -p 'ALCES_NMF_IcBL_r8u.tar.gz'
tar xzf ALCES_NMF_IcBL_r8u.tar.gz && cd ALCES_NMF_IcBL_r8u
sha256sum -c SHA256SUMS
cp -r NON1ASED.ALCES_NMF_IcBL_r8u $SNDATA_ROOT/models/NON1ASED/
mkdir -p $ALCES_DATA/run_SNANA/elastic/model_config
cp SIMGEN_INCLUDE_ALCES_NMF_IcBL_r8u.INPUT $ALCES_DATA/run_SNANA/elastic/model_config/
```

Sin `gh`, se puede bajar el archivo desde la página de releases del repo.

El include usa `PATH_NON1ASED: $SNDATA_ROOT/models/NON1ASED/NON1ASED.ALCES_NMF_IcBL_r8u`, así que
la biblioteca tiene que quedar en esa ruta.

## 2. Simular con el pipeline de ALCeS

`campaigns/templates_nmf_icbl_r8u.yaml` simula WFD y DDF de `baseline_v5.3.7_10yrs`, con
200 000 y 20 000 eventos, la misma configuración de las simulaciones del artículo:

```bash
python -m pipeline.compile_campaign --config campaigns/templates_nmf_icbl_r8u.yaml
python -m pipeline.run_campaign --launch campaigns/templates_nmf_icbl_r8u.yaml --dry-run
python -m pipeline.run_campaign --launch campaigns/templates_nmf_icbl_r8u.yaml
python -m pipeline.run_campaign --status build/templates_nmf_icbl_r8u
```

Para agregarla a otra campaña, basta con poner `- model: NMF_IcBL_r8u` en `classes:`. Por ejemplo,
en lugar de `V19_SNIcBL` dentro de una campaña completa.

## 3. Con SNANA directo

En el input de `snlc_sim.exe`:

```
INPUT_FILE_INCLUDE: $ALCES_DATA/run_SNANA/elastic/model_config/SIMGEN_INCLUDE_ALCES_NMF_IcBL_r8u.INPUT
```

También hay que poner el SIMLIB, los filtros (kcor) y `GENRANGE_PEAKMJD` de la simulación. El
include ya fija el modelo, la tasa (`DNDZ CC_S15 × 0.011`), `GENRANGE_REDSHIFT` y los pesos.

## Notas

- **Extinción:** no hay que agregar extinción del huésped. Los templates ya llevan la de cada
  objeto.
- **Validación:** la biblioteca reproduce la distribución de z, M y color de las Ic-BL de ZTF BTS
  sin ajustar MAGOFF ni MAGSMEAR. El detalle está en el artículo y en `results_ledger.csv`.
- **Código que la genera:** `nmf/run_grid.py` (corrida r8) y
  `nmf/export_snana.py --uv-trust 3300`, commit b2a3334.
