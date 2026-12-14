#!/bin/bash
# Single-cell pilot on GSE145197 liver hepatocytes: frozen slides baseline vs the reference-anchored
# count model (nb_ref, nb_ref_zon) and official scRitmo (scritmo_ref, scritmo_zhang), leave one mouse out.
# Submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed.
#
# Job 1, core arms (decides the stop rule), runs in the existing env, expect under 1 h:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=sc_core \
#     --cpus-per-task=4 --mem=16G --time=03:00:00 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err \
#     extensions/singlecell_pilot/run_sc.slurm --arms slides nb_ref nb_ref_zon \
#     --out extensions/singlecell_pilot/results/droin_sc_v1
#
# Job 2, official scRitmo (needs the scritmo env, see README), expect 3-5 h:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=sc_scritmo \
#     --export=ALL,CONDA_ENV=scritmo --cpus-per-task=8 --mem=24G --time=12:00:00 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err \
#     extensions/singlecell_pilot/run_sc.slurm --arms slides scritmo_ref scritmo_zhang \
#     --out extensions/singlecell_pilot/results/droin_sc_scritmo_v1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-faithful}"
fi
n="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=$n OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python -c "import sys; print(sys.version)"
python -m unittest discover -s extensions/singlecell_pilot/tests
python extensions/singlecell_pilot/sc_pilot.py --source droin "$@"
