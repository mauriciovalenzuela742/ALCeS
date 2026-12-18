# Simular con el template NMF de Ic-BL r9 (UV calibrado)

`NMF_IcBL_r9e` es r8u con el UV en reposo bajo 3300 Å reemplazado:
- **Forma:** CMFGEN he9–he12.
- **Calibración:** fotometría y espectros UV de 11 Ic-BL (Swift, SDSS y HST).
- **Diversidad entre objetos:** cada SED toma la desviación UV de una Ic-BL observada.

Sobre 3300 Å es idéntica a r8u. Tiene la misma tasa, los mismos pesos y el mismo `SNTYPE` 35, así
que reemplaza directamente a `NMF_IcBL_r8u` o a `V19_SNIcBL`.

| Modelo | UV | Uso |
|---|---|---|
| `NMF_IcBL_r9e` | c0 + ε de los objetos | referencia |
| `NMF_IcBL_r9elo` | c0 − 1σ | UV más brillante |
| `NMF_IcBL_r9ehi` | c0 + 1σ | UV más débil |

Los SED se bajan del release de GitHub **`templates-nmf-icbl-r9`**, archivo
`ALCES_NMF_IcBL_r9.tar.gz` (96 MB). Trae las tres bibliotecas.

## 1. Instalar (una vez)

```bash
gh release download templates-nmf-icbl-r9 -R mauriciovalenzuela742/ALCeS -p 'ALCES_NMF_IcBL_r9.tar.gz'
tar xzf ALCES_NMF_IcBL_r9.tar.gz && cd ALCES_NMF_IcBL_r9
sha256sum -c SHA256SUMS
cp -r NON1ASED.ALCES_NMF_IcBL_r9e* $SNDATA_ROOT/models/NON1ASED/
mkdir -p $ALCES_DATA/run_SNANA/elastic/model_config
cp SIMGEN_INCLUDE_ALCES_NMF_IcBL_r9e*.INPUT $ALCES_DATA/run_SNANA/elastic/model_config/
```

## 2. Simular con el pipeline de ALCeS

```bash
python -m pipeline.compile_campaign --config campaigns/templates_nmf_icbl_r9e.yaml
python -m pipeline.run_campaign --launch campaigns/templates_nmf_icbl_r9e.yaml
```

Para usar solo la referencia en otra campaña: `- model: NMF_IcBL_r9e` en `classes:`.

## Notas

- **Extinción:** no hay que agregar extinción del huésped, igual que en r8u.
- **Efecto frente a r8u** en LSST (baseline v5.3.7):
  - eficiencia WFD 1.87 → 1.93 %;
  - eficiencia DDF 4.16 → 4.43 %;
  - fracción de detectadas a z > 0.6 en DDF 0.185 → 0.235.
  - Detalle en `uv/r9_compare/r9_compare.md`.
- **Limitación:** bajo 2000 Å en reposo no hay datos de Ic-BL y la inclinación se congela ahí. A
  z ≳ 0.8, el color u − g de las detectadas depende de esa extrapolación.
- **Código:**
  - `nmf/uv_calib.py`: ajuste y ε por objeto;
  - `nmf/export_snana.py --uv-calib uv/icbl_uv_calib_hst_eps.json --uv-calib-scatter --uv-calib-eps-from objects`;
  - `slurm/r9e_uv.sh`;
  - commit c3ae0a1.
