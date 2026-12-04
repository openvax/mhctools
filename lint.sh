#!/bin/bash
set -o errexit

if [[ -z "${PYTHON:-}" ]]; then
  if command -v python >/dev/null 2>&1; then
    PYTHON="python"
  else
    PYTHON="python3"
  fi
fi

PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"

"${PYTHON_EXE}" -m ruff check mhctools tests scripts
echo 'Passes ruff check'

"${PYTHON_EXE}" -m ty check --python "${PYTHON_EXE}" --error-on-warning
echo 'Passes ty check'
