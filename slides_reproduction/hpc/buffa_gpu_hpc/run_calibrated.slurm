#!/bin/bash
# Slides-faithful rerun at the calibrated uniformity weight, plus its 20-replicate permutation null.
#
#   TASK=main  REPRODUCTION. Repo pipeline, all 10 populations, the stages that use WEIGHT:
#              0.15 -> core_single_cell + core_minibulk ; 0.2 -> expanded_minibulk.
#              Produces slide 13-25 quantities (phase metrics, densities, 21-gene windows).
#   TASK=null  CONTROL, not reproduction. robustness --suite null with null_repeats=20 at WEIGHT
#              (observed + 20 within dataset/donor/cell-type/depth gene permutations; malignant and
#              epithelial_all; all three stages, so the other-stage fits are a neighbouring-weight sensitivity).
#
# The weights come from the pre-registered calibration rule (validation_summary/uniformity_weight_calibration.py).
# A weight chosen to match slide 23 is method reproduction only and cannot support the biological claim.
#
# Reuses the inputs and CUDA tree that `submit_gpu.sh prepare` staged. Each weight gets its own
# results root, config and GPU gate; completed results elsewhere are never touched.
#
# Usage, from ~/buffa_hpc:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=buffa_cal_main_0.15 \
#     --cpus-per-task=6 --mem=48G --time=24:00:00 --gres=gpu:4g.40gb:1 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err buffa_gpu_hpc/run_calibrated.slurm main 0.15
# Resubmit the same command after a timeout; completed fits are reused (--resume).
set -euo pipefail
umask 077
TASK="${1:?Usage: run_calibrated.slurm main|null 0.15|0.2}"
WEIGHT="${2:?Usage: run_calibrated.slurm main|null 0.15|0.2}"
case "$WEIGHT" in
  0.15) STAGES=(--stage core_single_cell --stage core_minibulk) ;;
  0.2)  STAGES=(--stage expanded_minibulk) ;;
  *) echo "Weight must be one of the pre-registered calibrated values 0.15 or 0.2" >&2; exit 2 ;;
esac
[[ "$TASK" == main || "$TASK" == null ]] || { echo "Unknown task $TASK" >&2; exit 2; }
BASE="${SLURM_SUBMIT_DIR:?Submit from ~/buffa_hpc}"
cd "$BASE"
PACKAGE="$BASE/buffa_gpu_hpc"
CUDA="$BASE/code_cuda_fp64_v1/slides_reproduction"
FROZEN="$BASE/inputs_hpc_frozen/data/census/2025-11-08/frozen_feature_intersection"
BASECONFIG="$BASE/inputs_hpc_frozen/data/census/2025-11-08/analysis_feature_intersection.json"
RUN="$BASE/results/calibrated_weight_${WEIGHT}_v1"
CONFIG="$RUN/analysis_calibrated.json"
mkdir -p "$RUN" "$BASE/logs"
compgen -G "$BASE/results/validation_hpc_gpu_fp64_v1/prepare_passed_*.txt" > /dev/null \
  || { echo 'Run submit_gpu.sh prepare first' >&2; exit 1; }
source /software/miniconda3/etc/profile.d/conda.sh
conda activate buffa-gpu
export PYTHONNOUSERSITE=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg PYTHONUNBUFFERED=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
PY="$(command -v python)"
[[ "$PY" == */envs/buffa-gpu/bin/python ]] || { echo 'Unexpected environment' >&2; exit 1; }
printf 'Job %s task %s weight %s host %s\n' "${SLURM_JOB_ID:?SLURM only}" "$TASK" "$WEIGHT" "$(hostname)"
diff -u "$BASE/requirements-gpu.lock" <("$PY" -m pip freeze)
export PYTHONPATH="$CUDA"
cd "$CUDA"
# Config and gate are shared by main and null at the same weight: create them once, under a lock.
(
  flock 8
  if [[ ! -f "$CONFIG" ]]; then
    "$PY" - "$BASECONFIG" "$CONFIG" "$WEIGHT" <<'EOF'
import json, sys
cfg = json.load(open(sys.argv[1]))
cfg["model"]["uniformity_weight"] = float(sys.argv[3])
cfg["robustness"]["null_repeats"] = 20
cfg["calibration"] = {
    "uniformity_weight": float(sys.argv[3]),
    "rule": "argmin |V_malignant-0.0964|+|V_epithelial_all-0.0474|, seed-mean, per stage (pre-registered)",
    "source": "reproduction_results/sweep_20261209 via validation_summary/uniformity_weight_calibration.py",
    "interpretation": "weight chosen to match slide 23; method reproduction only, not evidence for the biological claim"}
json.dump(cfg, open(sys.argv[2], "x"), indent=2)
EOF
  fi
  GATE="$RUN/gpu_gate.json"
  if [[ -f "$GATE" ]]; then
    "$PY" "$PACKAGE/gate.py" --frozen "$FROZEN" --config "$CONFIG" --record "$GATE" --verify-only
  else
    "$PY" "$PACKAGE/gate.py" --frozen "$FROZEN" --config "$CONFIG" --record "$GATE"
  fi
) 8>"$BASE/.buffa_cal_${WEIGHT}_setup.lock"
exec 9>"$BASE/.buffa_cal_${TASK}_${WEIGHT}.lock"
flock -n 9 || { echo 'Duplicate job for this task and weight' >&2; exit 1; }
if [[ "$TASK" == main ]]; then
  # 10 populations x 2 stages (0.15) or x 1 stage (0.2), seed 20261203, 3 restarts.
  exec "$PY" -m census_cyclops.pipeline --frozen "$FROZEN" --config "$CONFIG" \
    --out "$RUN/pipeline" "${STAGES[@]}" --resume
fi
# (1 observed + 20 permutations) x 3 stages x 2 populations = 126 fits.
exec "$PY" -m census_cyclops.robustness --frozen "$FROZEN" --config "$CONFIG" \
  --out "$RUN/robustness" --suite null --resume
