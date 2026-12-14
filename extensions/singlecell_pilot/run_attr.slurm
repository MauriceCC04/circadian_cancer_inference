#!/bin/bash
# Attribution arms and shuffled-reference null on GSE145197 (see ATTRIBUTION.md for the stop rule).
# Submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed.
#   arms:  run_attr.slurm --mode arms --out extensions/singlecell_pilot/results/droin_attr_v1
#   null:  sbatch --array=0-9 run_attr.slurm --mode null --draws-per-task 10 --out ...
#   rule:  run_attr.slurm --mode decide --out ...
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-faithful}"
fi
n="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=$n OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python -c "import sys; print(sys.version)"
if [[ " $* " != *" decide "* ]]; then
  python -m unittest discover -s extensions/singlecell_pilot/tests
fi
python extensions/singlecell_pilot/attribution.py --source droin "$@"
