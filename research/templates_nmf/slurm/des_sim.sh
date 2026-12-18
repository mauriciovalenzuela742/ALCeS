#!/bin/bash
# Simulación de DES-SN5YR con SNANA (tarea T1 del plan frolicking-ember, 2026-12-17).
#
# Uso (en el cluster, desde ~/AUTOSIM/research/templates_nmf):
#   bash slurm/des_sim.sh <variante> <tipo> <ngen> [<genmodel_dir> <simgen_include>]
#     variante: etiqueta de la corrida (v19, prueba, mixta-YYYYMMDD, ...)
#     tipo:     ibc | ii   (input de V19 de DES5YR: des/upstream/sim_<tipo>_v19_li11revised_nodust.input)
#     ngen:     NGENTOT_LC
#     genmodel_dir + simgen_include (opcional): biblioteca NMF que reemplaza GENMODEL y las filas
#               NON1A del input de V19 (la mezcla por clase se anota en des/variantes.csv).
#
# El input se arma como: encuesta DES5YR (des/upstream/sim_des5yr_survey.input) + modelo, con
# GENVERSION, NGENTOT_LC y FORMAT_MASK. Salida en $SNDATA_ROOT/SIM/<GENVERSION>/ (como las demás sims).
# Cómputo por SLURM con --mem-per-cpu=3800M; antes de lanzar se revisa el disco del home.
set -euo pipefail
VAR=${1:?variante}; TYPE=${2:?tipo}; NGEN=${3:?ngen}; GM=${4:-}; INC=${5:-}
cd ~/AUTOSIM/research/templates_nmf
DISK_MAX_MB=${DISK_MAX_MB:-96500}   # se puede subir por entorno con autorización (2026-12-17: 97000)
used=$(du -sm ~ 2>/dev/null | cut -f1)
if [ "$used" -gt "$DISK_MAX_MB" ]; then echo "disco: ${used} MB > ${DISK_MAX_MB} MB; no lanzo" >&2; exit 1; fi

GENV=ALCES_DES5YR_${VAR}_${TYPE}
D=des/inputs; mkdir -p $D logs
IN=$D/SIM_${GENV}.input
UP=des/upstream/sim_${TYPE}_v19_li11revised_nodust.input
{
  echo "GENVERSION: $GENV"
  echo "NGENTOT_LC: $NGEN"
  echo "FORMAT_MASK: 32"
  # encuesta sin el bloque SIMGEN_DUMP original (se reemplaza por uno corto) y con la eficiencia de
  # z del huésped recortada a ≤ 1 (des/SEARCHEFF_zHOST_DES-SN5YR_clip1.DAT; la original aborta 11.05p)
  awk '/^SIMGEN_DUMP:/{skip=1; next} skip && /^#/{skip=0} !skip' des/upstream/sim_des5yr_survey.input \
    | sed "s#^SEARCHEFF_zHOST_FILE:.*#SEARCHEFF_zHOST_FILE: $PWD/des/SEARCHEFF_zHOST_DES-SN5YR_clip1.DAT#"
  echo "SIMGEN_DUMP: 14 CID GENTYPE SNTYPE NON1A_INDEX GENZ PEAKMJD PEAKMAG_g PEAKMAG_r PEAKMAG_i PEAKMAG_z SNRMAX MWEBV CUTMASK SIM_EFFMASK"
  if [ -z "$GM" ]; then
    sed -n '/DOCUMENTATION_END/,$p' "$UP" | tail -n +2
  else
    sed -n '/DOCUMENTATION_END/,$p' "$UP" | tail -n +2 | grep -v -E "^\s*(GENMODEL|NON1A:)"
    echo "GENMODEL: $GM"
    grep "^NON1A:" "$INC"
  fi
} > "$IN"

# mismo entorno que las campañas NMF (campaigns/templates_nmf_icbl_r6x.yaml, snana_login_setup)
SP=/home/modules/spack/opt/spack/linux-rocky9-zen4
LIBS=$SP/aocc-4.2.0/cfitsio-4.4.0-3g3y7mzaigrbbxm3e2lmghmg37cavzge/lib:$SP/gcc-14.2.0/gsl-2.8-qpko6b5lua5ufqfpif2g6zzeecls7gxk/lib
A=$HOME/AUTOSIM   # ALCES_REPO: bin/snana_custom/snlc_sim.exe (MXOBS_SIMLIB ampliado; GSL 2.8)
sbatch -J "des_${VAR}_${TYPE}" -p general -n 1 --mem-per-cpu=3800M -t 08:00:00 \
  -o "logs/des_${VAR}_${TYPE}_%j.out" --wrap \
  "ml SNANA/11.05p; export SNDATA_ROOT=\$HOME/SNDATA_ROOT; export PATH=$A/bin/snana_custom:\$PATH; export LD_LIBRARY_PATH=$LIBS:\$LD_LIBRARY_PATH; snlc_sim.exe $IN"
echo "input: $IN"
