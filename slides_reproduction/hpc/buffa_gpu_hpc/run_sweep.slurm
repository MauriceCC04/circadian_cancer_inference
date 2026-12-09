#!/bin/bash
# Uniformity-weight calibration sweep (slides 12, 22-23). NOT yet executed.
#
# Purpose: the slides never state the uniformity-loss weight. This sweep finds the weight at which
# the reconstruction's Kuiper V matches the printed slide-23 values (malignant 0.0964, epithelial-all
# 0.0474). That is a calibration of an undocumented setting for METHODOLOGICAL REPRODUCTION. It is
# not validation, and it must be reported as "weight chosen to match the slide".
#
# Reuses the inputs and CUDA tree that `prepare` already staged, with a separate config and run
# root, so the completed validation_hpc_gpu_fp64_v1 results and gate are not touched.
#
# Usage, from ~/buffa_hpc (the same directory submit_gpu.sh uses):
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=buffa_sweep \
#     --cpus-per-task=6 --mem=48G --time=24:00:00 --gres=gpu:4g.40gb:1 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err buffa_gpu_hpc/run_sweep.slurm
# Resubmit the same command after a timeout; completed fits are reused (--resume).
set -euo pipefail
umask 077
BASE="${SLURM_SUBMIT_DIR:?Submit from ~/buffa_hpc}"
cd "$BASE"
PACKAGE="$BASE/buffa_gpu_hpc"
CUDA="$BASE/code_cuda_fp64_v1/slides_reproduction"
FROZEN="$BASE/inputs_hpc_frozen/data/census/2025-11-08/frozen_feature_intersection"
BASECONFIG="$BASE/inputs_hpc_frozen/data/census/2025-11-08/analysis_feature_intersection.json"
RUN="$BASE/results/sweep_uniformity_weight_v1"
CONFIG="$RUN/analysis_sweep.json"
mkdir -p "$RUN"
compgen -G "$BASE/results/validation_hpc_gpu_fp64_v1/prepare_passed_*.txt" > /dev/null \
  || { echo 'Run submit_gpu.sh prepare first' >&2; exit 1; }
source /software/miniconda3/etc/profile.d/conda.sh
conda activate buffa-gpu
export PYTHONNOUSERSITE=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg PYTHONUNBUFFERED=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
PY="$(command -v python)"
diff -u "$BASE/requirements-gpu.lock" <("$PY" -m pip freeze)
# Write the sweep config once. The grid is fixed in advance and is not edited after results are seen.
if [[ ! -f "$CONFIG" ]]; then
  "$PY" - "$BASECONFIG" "$CONFIG" <<'EOF'
import json, sys
cfg = json.load(open(sys.argv[1]))
cfg["robustness"]["uniformity_weights"] = [0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0]
cfg["robustness"]["seeds"] = [20261203, 20261217, 20261229]
cfg["sweep_purpose"] = "calibrate undocumented uniformity weight to printed slide-23 V; reproduction only"
json.dump(cfg, open(sys.argv[2], "x"), indent=2)
EOF
fi
export PYTHONPATH="$CUDA"
cd "$CUDA"
GATE="$RUN/gpu_gate.json"
if [[ -f "$GATE" ]]; then
  "$PY" "$PACKAGE/gate.py" --frozen "$FROZEN" --config "$CONFIG" --record "$GATE" --verify-only
else
  "$PY" "$PACKAGE/gate.py" --frozen "$FROZEN" --config "$CONFIG" --record "$GATE"
fi
exec 9>"$BASE/.buffa_sweep.lock"
flock -n 9 || { echo 'Duplicate sweep job' >&2; exit 1; }
# 8 weights x 3 seeds x 3 stages x 2 populations = 144 fits.
exec "$PY" -m census_cyclops.robustness --frozen "$FROZEN" --config "$CONFIG" \
  --out "$RUN/robustness" --suite regularization --resume
