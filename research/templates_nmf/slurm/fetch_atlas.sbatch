#!/bin/bash
# ============================================================================
# fetch_atlas.sbatch -- baja la fotometría forzada de ATLAS de las Ic-BL de ZTF
# Uso:
#     cd ~/AUTOSIM/research/templates_nmf
#     sbatch slurm/fetch_atlas.sbatch [args extra de assemble/forced_phot.py]
#
# Recursos: el trabajo es solo red (pedidos a la cola de ATLAS y espera de cada
# tarea), un hilo; la corrida del 2026-11-30 (job 18871443) usó ~100 MB y 0.04%
# de CPU en 9.6 h; por eso 1 CPU y 300 MB. El tiempo lo pone
# la cola de ATLAS (minutos por objeto): 24 h de margen para ~100 objetos. Se
# puede relanzar: salta los objetos ya guardados en catalog/objects/raw/atlas_fp.
#
# Credenciales: ~/.config/alces/atlas.env (permisos 600, fuera del repo) con
#     export ATLAS_USER='...'
#     export ATLAS_PASS='...'
# ============================================================================
#SBATCH -J atlas_fp
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=300M
#SBATCH -t 1-00:00:00
#SBATCH -o logs/atlas_fp_%j.out
#SBATCH -e logs/atlas_fp_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load python/3.12.3-legacy-skylake
source venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

set -a
. "$HOME/.config/alces/atlas.env"
set +a

python -u assemble/forced_phot.py fetch-atlas --min-points 0 "$@"
echo "archivos ATLAS: $(ls catalog/objects/raw/atlas_fp | wc -l)"
