#!/bin/bash
# Biblioteca r9 de Ic-BL: r8u + forma UV de CMFGEN (he9–he12, plan B) + calibración híbrida con datos
# (plan UV, A5–A6, 2026-12-18). Mismas opciones de export que r8u (slurm/zext_uv_variants.sh).
#
# Variantes (calibración uv/icbl_uv_calib_hst.json: Swift + SDSS + HST, 11 Ic-BL):
#   r9    media + ε por SED ~ N(0, σ_int)      (diversidad UV de la población; la de referencia)
#   r9m   solo la media, sin ε                  (aísla el efecto de la diversidad)
#   r9lo  c0 − 1·c0_err, con ε                   (UV más brillante: incertidumbre de la media)
#   r9hi  c0 + 1·c0_err, con ε                   (UV más débil)
#   r9ctl sin prior ni calibración: control, debe reproducir r8u SED a SED (no se simula)
# Luego copia las bibliotecas al árbol de SNANA y lanza la campaña templates_nmf_icbl_r9 (WFD + DDF,
# misma semilla que r8u). Uso (cluster, login node, con nohup): bash slurm/r9_uv.sh
set -e
cd ~/AUTOSIM/research/templates_nmf
DISK_MAX_MB=${DISK_MAX_MB:-196000}
R=nmf/out/icbl_full/r8/icbl; S=nmf/out/snana_r9
CAL=uv/icbl_uv_calib_hst.json; CM=catalog/objects/raw/dessart20_cmfgen/cmfgen_dessart20.npz
COMMON="--run $R/bolstretch2_A --k 6 --lf vmax --mlim ZTF=18.5,PTF=20.5,CfA=18.0,CSP=18.0,OSC=18.0 \
 --index0 801 --extend v19 --rise-match 0.5 --explosion assemble/out/explosion_r8/explosion.csv \
 --fill-spectra assemble/out/uvnir_fill/binned.csv --fill-ebv mw --uv-trust 3300"
UV="--uv-prior cmfgen --cmfgen-dir $CM --cmfgen-models he9 he10 he11 he12 --uv-join 3300 --uv-calib $CAL"
declare -A EXTRA=( [r9]="$UV --uv-calib-scatter" [r9m]="$UV" [r9lo]="$UV --uv-calib-scatter --uv-calib-shift -1"
                   [r9hi]="$UV --uv-calib-scatter --uv-calib-shift 1" [r9ctl]="" )
u=$(du -s --block-size=1M $HOME | cut -f1); echo "uso_MB $u (tope $DISK_MAX_MB)"; [ "$u" -lt "$DISK_MAX_MB" ]
JOBS=""
for tag in r9 r9m r9lo r9hi r9ctl; do
  N=ALCES_NMF_IcBL_$tag
  j=$(sbatch --parsable -p general -c 1 --mem=3800M -t 1:00:00 -o tmp/r9_export_${tag}_%j.out \
      slurm/export_snana.sbatch $COMMON ${EXTRA[$tag]} --name $N \
      --path-in-include $HOME/run_SNANA/elastic/model_libs_updates/NON1ASED.$N --out $S)
  JOBS="$JOBS $j"
done
for j in $JOBS; do until [ -z "$(squeue -h -j $j 2>/dev/null)" ]; do sleep 20; done; done
for j in $JOBS; do sacct -j $j -X -n -o jobid,state,elapsed; [ "$(sacct -j $j -X -n -o state | tr -d ' ')" = COMPLETED ]; done
# Regresión: el control sin las opciones nuevas reproduce r8u SED a SED.
for f in nmf/out/snana_r8u/NON1ASED.ALCES_NMF_IcBL_r8u/nmf_*.SED.gz; do
  b=$(basename $f)
  cmp -s <(zcat $f | grep -v '^#') <(zcat $S/NON1ASED.ALCES_NMF_IcBL_r9ctl/$b | grep -v '^#') \
    || { echo "r9ctl difiere de r8u en $b"; exit 1; }
done
echo "r9ctl = r8u en todos los SED"
for tag in r9 r9m r9lo r9hi; do
  N=ALCES_NMF_IcBL_$tag
  rm -rf ~/run_SNANA/elastic/model_libs_updates/NON1ASED.$N
  cp -r $S/NON1ASED.$N ~/run_SNANA/elastic/model_libs_updates/
  chmod 750 ~/run_SNANA/elastic/model_libs_updates/NON1ASED.$N; chmod 640 ~/run_SNANA/elastic/model_libs_updates/NON1ASED.$N/*
  cp $S/SIMGEN_INCLUDE_$N.INPUT ~/run_SNANA/elastic/model_config/
  chmod 640 ~/run_SNANA/elastic/model_config/SIMGEN_INCLUDE_$N.INPUT
  # registro en el catálogo de modelos (una vez)
  grep -q "^NMF_IcBL_$tag:" ~/AUTOSIM/pipeline/models.yaml || printf '\n# Plan UV A5 (2026-12-18): r9 = r8u + CMFGEN he9-he12 + calibracion UV (%s)\nNMF_IcBL_%s:\n  simgen_include: "${ALCES_DATA}/run_SNANA/elastic/model_config/SIMGEN_INCLUDE_ALCES_NMF_IcBL_%s.INPUT"\n  ngen_wfd: 200000\n  ngen_ddf: 20000\n' "$tag" "$tag" "$tag" >> ~/AUTOSIM/pipeline/models.yaml
done
cd ~/AUTOSIM
sed -e 's/^name: "templates_nmf_icbl_r8u"/name: "templates_nmf_icbl_r9"/' \
    -e 's/^description: .*/description: "Ic-BL r9: r8u + UV CMFGEN calibrado (r9, r9m, r9lo, r9hi), WFD y DDF"/' \
    -e 's/^  - model: NMF_IcBL_r8u$/  - model: NMF_IcBL_r9\n  - model: NMF_IcBL_r9m\n  - model: NMF_IcBL_r9lo\n  - model: NMF_IcBL_r9hi/' \
    campaigns/templates_nmf_icbl_r8u.yaml > campaigns/templates_nmf_icbl_r9.yaml
grep -n "model:\|^name" campaigns/templates_nmf_icbl_r9.yaml
set +e; source activate_all.sh >/dev/null 2>&1
python -m pipeline.compile_campaign --config campaigns/templates_nmf_icbl_r9.yaml | tail -2
python -m pipeline.run_campaign --launch campaigns/templates_nmf_icbl_r9.yaml | tail -10
