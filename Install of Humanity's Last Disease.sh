#!/usr/bin/env bash
set -euo pipefail

# Resolve the project folder even when launched from elsewhere or via a link.
launcher="$(readlink -f -- "${BASH_SOURCE[0]}")"
installer="$(dirname -- "$launcher")/scripts/install_human.sh"
if [[ ! -f "$installer" ]]; then
    echo "The installer needs the complete project folder. Extract all files and try again." >&2
    exit 1
fi

exec bash "$installer" "$@"
