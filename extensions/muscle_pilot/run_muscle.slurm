#!/bin/bash
# Muscle pilot: frozen slides baseline vs CHIRAL (and clock panel, clock_seed) on GSE108539.
# One CPU job, expect 30-60 minutes. Needs Rscript (base R only) on the compute node.
# First, on the login node: bash extensions/human_transfer/fetch_data.sh && bash extensions/muscle_pilot/fetch_extra.sh
# Then submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=muscle \
#     --cpus-per-task=4 --mem=8G --time=03:00:00 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/muscle_pilot/run_muscle.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-faithful}"
fi
command -v Rscript >/dev/null || { echo "Rscript not found: module load R, or conda install -c conda-forge r-base" >&2; exit 1; }
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python -m unittest discover -s extensions/muscle_pilot/tests
python extensions/muscle_pilot/muscle_pilot.py --source geo --out extensions/muscle_pilot/results/muscle_v1 "$@"
