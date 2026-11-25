#!/bin/bash
# ============================================================================
# diag_residuals.sbatch -- residuos fuera de muestra del NMF por banda y fase
# Uso:
#     cd ~/AUTOSIM/research/templates_nmf
#     sbatch slurm/diag_residuals.sbatch [args de nmf/diag_residuals.py]
# ============================================================================
#SBATCH -J nmf_diag
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 3:00:00
#SBATCH -o logs/nmf_diag_%j.out
#SBATCH -e logs/nmf_diag_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load python/3.12.3-legacy-skylake
source venv/bin/activate
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

python nmf/diag_residuals.py "$@"
