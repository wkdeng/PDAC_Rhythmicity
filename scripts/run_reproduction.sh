#!/usr/bin/env bash
set -euo pipefail
# Use the existing Docker-hosted notebook environment. No container is created.
project_root="${WORKSPACE_ROOT:-/home/wdeng3/workspace/Codespace}/PDAC_Rhythmicity_150"
if [[ $# -eq 0 ]]; then set -- check; fi
exec docker exec -w "$project_root" jptsvr sh -c '
python_exec=python
if [ -x .venv/bin/python ]; then python_exec=.venv/bin/python; fi
exec "$python_exec" scripts/reproduce_pdac150.py "$@"
' sh "$@"
