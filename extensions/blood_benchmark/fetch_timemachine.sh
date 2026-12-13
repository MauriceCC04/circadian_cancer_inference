#!/usr/bin/env bash
# Clone TimeMachine (Huang & Braun 2023) at the pinned commit into external/ (not committed: the repository has
# no licence file) and export its sample metadata (study, donor, LocalTime, DLMO25, CPhrs) for independent.py.
# Needs git and R (base R only for the export; glmnet for the TimeMachine arm itself).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
DEST="$HERE/external/TimeMachine"
COMMIT=122d095d147557e20842cca55eb454d42b589375
mkdir -p "$HERE/external"
if [ ! -d "$DEST/.git" ]; then
  git clone -q https://github.com/pepperhuang/TimeMachine "$DEST"
fi
git -C "$DEST" checkout -q "$COMMIT"
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
check() {
  got=$(sha "$DEST/$1")
  if [ "$got" != "$2" ]; then echo "SHA MISMATCH $1: $got" >&2; exit 1; fi
  echo "ok $1"
}
check TimeStampFns.R 5e67df0533d83be5f16ac32f7dade6ff092a77b199a1023cc5a227cde4395609
check cycling_list.RData 8a7cb47425c4c7f41b282c23f4d80f3397e62f6f5de2c1f5fba011be80d33fba
check data/TMexampleData.Rdata 1484dbaf0724b9e8df499385a87200d4bd93f13cb6c3b967e32a80f08d113676
Rscript -e "load('$DEST/data/TMexampleData.Rdata'); write.table(all.meta, '$HERE/external/timemachine_meta.tsv', sep='\t', quote=FALSE, row.names=FALSE)"
echo "timemachine_meta.tsv $(sha "$HERE/external/timemachine_meta.tsv") (expected caee2fa502bd1760ae474e38f81ac00c31bc926b872ee3b5db6e695a6e90f816 with R 4.3)"
Rscript -e 'cat("glmnet", as.character(packageVersion("glmnet")), "\n")' || echo "glmnet NOT installed"
