#!/bin/bash
# Official DCPR (pinned commit) on the same units. Array over scenario x seed-mode x seed.
# Index i -> scenario = SCEN[i % 3], mode = MODES[(i / 3) % 2], seed = 42 + i / 6.
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --array=0-5%4 --cpus-per-task=4 --mem=16G \
#     --time=24:00:00 --output=logs/dcpr_%A_%a.out extensions/faithful_methods/run_dcpr.slurm
# --array=0-5 is one seed per arm; 0-17 is three seeds. %4 keeps at most four jobs running.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-dcpr}"
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} TF_NUM_INTRAOP_THREADS=${SLURM_CPUS_PER_TASK:-1} PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
SCEN=(balanced half_cycle dominant); MODES=(none atger)
i=${SLURM_ARRAY_TASK_ID}
S=${SCEN[$((i % 3))]}; M=${MODES[$(((i / 3) % 2))]}; SEED=$((42 + i / 6))
R=extensions/faithful_methods/results/droin_v1
python extensions/faithful_methods/run_dcpr.py --units "$R/units_$S.npz" --dcpr "${DCPR_DIR:-$HOME/DCPR_V1.0}" \
  --seeds "$M" --seed "$SEED" --epochs "${EPOCHS:-20000}" --out "$R/dcpr/${S}_${M}_seed${SEED}"
