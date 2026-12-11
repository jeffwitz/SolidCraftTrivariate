#!/bin/sh
# Launch the installed Linux native CAD/simulation kit from any working directory.
set -eu
kit=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
profile=${XDG_DATA_HOME:-"$HOME/.local/share"}/solidcraft-trivariate/simulation
if [ "$#" -eq 0 ]; then
    set -- --new-document
fi
exec python3 "$kit/scripts/solidcraft_compact_desktop.py" "$kit"/solidcraft-trivariate-*.zip \
    --profile "$profile" "$@"
