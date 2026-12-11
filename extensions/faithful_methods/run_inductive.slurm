#!/bin/bash
# PCA baseline, frozen CYCLOPS reproduction, CYCLOPS on PENN's genes, PENN-2024 (paper and centred-code variant).
# One job per scenario; seeds inside. Submit from the repository root after `compare.py prepare` (see README).
#   for S in balanced half_cycle dominant; do
#     sbatch --account="$(whoami)" --partition=stud --qos=stud --cpus-per-task=4 --mem=16G --time=12:00:00 \
#       --job-name=fm_$S --output=logs/fm_%x_%j.out --export=ALL,SCENARIO=$S extensions/faithful_methods/run_inductive.slurm
#   done
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-faithful}"
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
R=extensions/faithful_methods/results/droin_v1
python extensions/faithful_methods/compare.py run --units-dir "$R" --scenarios "${SCENARIO:?}" \
  --seeds ${SEEDS:-0 1 2 3 4} --tag "${SCENARIO}" --out "$R"
