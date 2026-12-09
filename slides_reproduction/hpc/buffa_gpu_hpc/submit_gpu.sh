#!/bin/bash
set -euo pipefail
BASE="$(cd "$(dirname "$0")/.." && pwd)"
cd "$BASE"
mkdir -p logs results
TASK="${1:?Usage: bash buffa_gpu_hpc/submit_gpu.sh prepare|gate|scope|panel|null|donor|heldout|review [afterok-job-id]}"
DEPENDENCY="${2:-}"
ACCOUNT="$(whoami)"
case "$TASK" in
  prepare) CPUS=4; MEM=32G; WALL=02:00:00; GPU=() ;;
  gate) CPUS=6; MEM=48G; WALL=02:00:00; GPU=(--gres=gpu:4g.40gb:1) ;;
  scope|panel|null|donor|heldout) CPUS=6; MEM=48G; WALL=24:00:00; GPU=(--gres=gpu:4g.40gb:1) ;;
  review) CPUS=1; MEM=4G; WALL=01:00:00; GPU=() ;;
  *) echo "Unknown task $TASK" >&2; exit 2 ;;
esac
D=()
if [[ -n "$DEPENDENCY" ]]; then
  [[ "$DEPENDENCY" =~ ^[0-9]+$ ]] || { echo 'Expected numeric job ID' >&2; exit 2; }
  D=(--dependency="afterok:$DEPENDENCY" --kill-on-invalid-dep=yes)
fi
# Do not allow biological jobs unless the actual live gate passed. The compute
# job checks its exact GPU/runtime/source/input identity again before starting.
if [[ "$TASK" =~ ^(scope|panel|null|donor|heldout)$ ]]; then
  [[ -f results/validation_hpc_gpu_fp64_v1/gpu_gate.json ]] || { echo 'Run the CUDA scientific gate first' >&2; exit 1; }
fi
sbatch --parsable --account="$ACCOUNT" --partition=stud --qos=stud \
  --job-name="buffa_gpu_$TASK" --cpus-per-task="$CPUS" --mem="$MEM" --time="$WALL" \
  --output='logs/%x_%j.out' --error='logs/%x_%j.err' \
  "${GPU[@]}" "${D[@]}" "$BASE/buffa_gpu_hpc/run_gpu.slurm" "$TASK"
