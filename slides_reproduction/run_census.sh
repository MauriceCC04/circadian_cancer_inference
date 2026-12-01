#!/bin/sh
# Run from the repository with an isolated Python 3.12 Census environment.
set -eu
cd "$(dirname "$0")"
env_dir=.venv-census
python="$env_dir/bin/python"

if [ ! -x "$python" ]; then
    if command -v python3.12 >/dev/null 2>&1; then
        interpreter=python3.12
    elif command -v brew >/dev/null 2>&1 && [ -x "$(brew --prefix python@3.12)/bin/python3.12" ]; then
        interpreter="$(brew --prefix python@3.12)/bin/python3.12"
    else
        echo 'Python 3.12 is required for this launcher. On macOS, run: brew install python@3.12' >&2
        exit 1
    fi
    "$interpreter" -m venv "$env_dir"
    printf '*\n' > "$env_dir/.gitignore"
fi
"$python" -c 'import sys; sys.exit(0 if sys.version_info[:2] == (3, 12) else "Expected Python 3.12 in .venv-census. Use a fresh Census environment.")'
"$python" -m pip install -r requirements-census.txt
exec "$python" audit_census.py "$@"
