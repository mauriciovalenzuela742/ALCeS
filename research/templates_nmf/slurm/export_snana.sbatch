#!/bin/bash
# ============================================================================
# export_snana.sbatch -- exporta un template NMF a SNANA (NON1ASED)
# Uso:
#     cd ~/AUTOSIM/research/templates_nmf
#     sbatch slurm/export_snana.sbatch [args de nmf/export_snana.py]
# ============================================================================
#SBATCH -J nmf_snana
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 1:00:00
#SBATCH -o logs/nmf_snana_%j.out
#SBATCH -e logs/nmf_snana_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load python/3.12.3-legacy-skylake
source venv/bin/activate
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}

python nmf/export_snana.py "$@"
