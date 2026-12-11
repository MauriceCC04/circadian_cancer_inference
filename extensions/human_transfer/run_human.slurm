#!/bin/bash
# Timed human pilot: reference transfer (human_transfer.py) and clock-seeded discovery (human_seed.py).
# One CPU job, expect 20-40 minutes.
# First, on the login node: bash extensions/human_transfer/fetch_data.sh
# Then submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=human_tx \
#     --cpus-per-task=4 --mem=8G --time=01:30:00 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/human_transfer/run_human.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-faithful}"
fi
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python -m unittest discover -s extensions/human_transfer/tests
python extensions/human_transfer/human_transfer.py --source geo \
  --out extensions/human_transfer/results/human_timed_v1 || echo "human_transfer.py failed (exit $?)" >&2
python extensions/human_transfer/human_seed.py --source geo \
  --out extensions/human_transfer/results/human_seed_v1
