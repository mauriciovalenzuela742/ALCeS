#!/bin/bash
# ============================================================================
# run_grid.sbatch -- NMF de curvas de luz sobre imagenes GP (ln lambda x t)
# ----------------------------------------------------------------------------
# Grilla: clase (snii, sesn) x alineacion (bol, band, perlambda) x caso
# (A: fotometria + sintetica de espectros; B: solo fotometria).
# Necesita el venv propio con gpimg (no el del simulador):
#     cd ~/AUTOSIM/research/templates_nmf
#     module load python/3.12.3-legacy-skylake
#     python -m venv venv && source venv/bin/activate
#     pip install -r requirements.txt
# y las tablas de assemble/out/ (distances.csv, synphot.csv, photometry.csv).
# Uso:
#     cd ~/AUTOSIM/research/templates_nmf
#     sbatch slurm/run_grid.sbatch [args extra de run_grid.py]
# ============================================================================
#SBATCH -J nmf_grid
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH -o logs/nmf_grid_%j.out
#SBATCH -e logs/nmf_grid_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load python/3.12.3-legacy-skylake
source venv/bin/activate
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

python -c "import gpimg; print('gpimg', gpimg.build_info())"
python nmf/run_grid.py "$@"
python nmf/compare_grid.py
