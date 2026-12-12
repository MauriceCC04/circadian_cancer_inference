#!/bin/bash
# Official scRitmo (andreasalati/scritmo, MIT per its pyproject), pinned to one commit, for the scritmo_* arms.
# Run from the repository root (or ~/buffa_timed) on a machine with internet; the HPC login node is fine.
# Clones into tools/scritmo (about 60 MB with history) and copies the packaged Zhang core-clock reference
# next to sc_pilot.py (ignored by git; its hash goes into run_config.json).
set -euo pipefail
commit=545185b7c48615b354528feff4cef9446e89efb5
dest=tools/scritmo
if [[ ! -d "$dest/.git" ]]; then
  mkdir -p tools
  git clone --quiet https://github.com/andreasalati/scritmo.git "$dest"
fi
git -C "$dest" fetch --quiet origin
git -C "$dest" checkout --quiet "$commit"
cp "$dest/ccg_zhang_context.csv" extensions/singlecell_pilot/ccg_zhang_context.csv
{
  echo "scRitmo checked out: $(date -u +%Y-%m-%dT%H:%MZ); commit $(git -C "$dest" rev-parse HEAD)"
  (cd extensions/singlecell_pilot && if command -v sha256sum >/dev/null; then sha256sum ccg_zhang_context.csv; else shasum -a 256 ccg_zhang_context.csv; fi)
} | tee extensions/singlecell_pilot/PROVENANCE_scritmo.txt
