#!/bin/bash
# Submit only with submit_gpu.sh. It sets resources for each stage.
set -euo pipefail
umask 077
BASE="${SLURM_SUBMIT_DIR:?Submit from ~/buffa_hpc}"
cd "$BASE"
TASK="${1:?Task required}"
PACKAGE="$BASE/buffa_gpu_hpc"
CPU="$BASE/code/slides_reproduction"
CUDA="$BASE/code_cuda_fp64_v1/slides_reproduction"
FROZEN="$BASE/inputs_hpc_frozen/data/census/2025-11-08/frozen_feature_intersection"
CONFIG="$BASE/inputs_hpc_frozen/data/census/2025-11-08/analysis_feature_intersection.json"
RUN="$BASE/results/validation_hpc_gpu_fp64_v1"
mkdir -p "$RUN"
source /software/miniconda3/etc/profile.d/conda.sh
conda activate buffa-gpu
export PYTHONNOUSERSITE=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg PYTHONUNBUFFERED=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH="$CPU"
PY="$(command -v python)"
[[ "$PY" == */envs/buffa-gpu/bin/python ]] || { echo 'Unexpected environment' >&2; exit 1; }
printf 'Job %s task %s host %s python %s\n' "${SLURM_JOB_ID:?SLURM only}" "$TASK" "$(hostname)" "$PY"
# Freeze environment identity; never install or update inside scientific jobs.
if [[ -f "$BASE/requirements-gpu.lock" ]]; then
  diff -u "$BASE/requirements-gpu.lock" <("$PY" -m pip freeze)
else
  echo 'Original requirements-gpu.lock missing' >&2; exit 1
fi
if [[ "$TASK" == prepare ]]; then
  # Cross-process exclusion on the shared filesystem. No existing fit output touched.
  exec 9>"$BASE/.buffa_prepare.lock"
  flock -n 9 || { echo 'Another preparation job holds the lock' >&2; exit 1; }
  "$PY" "$PACKAGE/filesystem_probe.py" "$RUN"
  "$PY" "$PACKAGE/stage_inputs.py" "$BASE/census_colab_input.zip" "$BASE/inputs_hpc_frozen"
  "$PY" "$PACKAGE/install_backend.py" "$BASE/code" "$BASE/code_cuda_fp64_v1"
  "$PY" -m pip check
  "$PY" "$PACKAGE/test_backend_local.py"
  (cd "$CPU" && "$PY" -m unittest discover -s census_cyclops/tests -v) 2>&1 | tee "$RUN/cpu_tests_${SLURM_JOB_ID}.txt"
  cp "$BASE/requirements-gpu.lock" "$RUN/requirements-gpu_${SLURM_JOB_ID}.txt"
  cp "$BASE/code_cuda_fp64_v1/CUDA_SOURCE.json" "$RUN/cuda_source_${SLURM_JOB_ID}.json"
  cd "$CPU"
  "$PY" -m census_cyclops.cohort_audit --frozen "$FROZEN" --config "$CONFIG" --out "$RUN/cohort_audit_${SLURM_JOB_ID}"
  printf 'prepare job %s completed\n' "$SLURM_JOB_ID" > "$RUN/prepare_passed_${SLURM_JOB_ID}.txt"
  echo 'PASS preparation and CPU regression tests'
  exit 0
fi
# Review uses the original CPU implementation and can run without a GPU.
if [[ "$TASK" == review ]]; then
  cd "$CPU"
  OUT="$BASE/results/validation_hpc_gpu_fp64_v1_review_${SLURM_JOB_ID}.zip"
  "$PY" -m census_cyclops.review_bundle create --source "hpc=$RUN" --out "$OUT" > "${OUT%.zip}_create.json"
  "$PY" -m census_cyclops.review_bundle verify "$OUT" > "${OUT%.zip}_verify.json"
  echo "Review ZIP: $OUT"
  exit 0
fi
# Refuse an absent preflight. Gate and biological jobs use the SAME CUDA code.
compgen -G "$RUN/prepare_passed_*.txt" > /dev/null || { echo 'Preparation not passed' >&2; exit 1; }
export PYTHONPATH="$CUDA"
cd "$CUDA"
GATE="$RUN/gpu_gate.json"
ARGS=(--frozen "$FROZEN" --config "$CONFIG" --record "$GATE")
if [[ "$TASK" == gate ]]; then
  exec 9>"$BASE/.buffa_gpu_gate.lock"
  flock -n 9 || { echo 'Another gate job holds the lock' >&2; exit 1; }
  if [[ -f "$GATE" ]]; then
    "$PY" "$PACKAGE/gate.py" "${ARGS[@]}" --verify-only
  else
    "$PY" "$PACKAGE/gate.py" "${ARGS[@]}"
  fi
  exit 0
fi
"$PY" "$PACKAGE/gate.py" "${ARGS[@]}" --verify-only
# Each experiment owns its output root; never run duplicate experiments concurrently.
exec 9>"$BASE/.buffa_gpu_${TASK}.lock"
flock -n 9 || { echo 'Duplicate experiment job' >&2; exit 1; }
case "$TASK" in
  scope) SUITE=fitting_scope ;;
  null|donor|heldout) SUITE="$TASK" ;;
  panel) exec "$PY" -m census_cyclops.matched_panel --frozen "$FROZEN" --config "$CONFIG" --out "$RUN/panel" --resume ;;
  *) echo "Unknown task: $TASK" >&2; exit 2 ;;
esac
exec "$PY" -m census_cyclops.robustness --frozen "$FROZEN" --config "$CONFIG" --out "$RUN/$TASK" --suite "$SUITE" --resume
