#!/bin/sh
set -eu

repository_root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
cd "$repository_root"
command -v solidcraft-cli >/dev/null 2>&1 || {
    echo "solidcraft-cli must be available on PATH" >&2
    exit 127
}
solidcraft_version=$(solidcraft-cli --version)
case "$solidcraft_version" in
    *"0.51.2"*) ;;
    *)
        echo "expected SolidCraft 0.51.2; got: $solidcraft_version" >&2
        exit 1
        ;;
esac

output_dir=build/solidcraft-direct-records
python3 tests/solidcraft_direct_records/generate_probe.py
solidcraft-cli run "$output_dir/add-and-inspect.json" --results \
    --json-out "$output_dir/add-and-inspect.out.json" --validation each_feature
python3 tests/solidcraft_direct_records/build_sidecar_from_host.py
solidcraft-cli run "$output_dir/reopen-query.json" --in "$output_dir/record-import.sc" \
    --results --json-out "$output_dir/reopen-query.out.json" --validation each_feature
python3 tests/solidcraft_direct_records/verify_probe.py
