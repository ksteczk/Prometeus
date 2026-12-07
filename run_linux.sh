#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_PY="${SCRIPT_DIR}/.venv-linux/bin/python"

if [[ ! -x "${VENV_PY}" ]]; then
    echo "Linux virtualenv not found at ${SCRIPT_DIR}/.venv-linux" >&2
    exit 1
fi

exec "${VENV_PY}" -m prometeus "$@"
