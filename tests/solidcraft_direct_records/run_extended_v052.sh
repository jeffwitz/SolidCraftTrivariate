#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
cd "$root"
version=$(solidcraft-cli --version)
case "$version" in *"0.52.0"*) ;; *) echo "expected SolidCraft 0.52.0; got $version" >&2; exit 1;; esac

out=build/solidcraft-direct-records-0.52.0
python3 tests/solidcraft_direct_records/generate_half_cylinder_v052.py
python3 tests/solidcraft_direct_records/generate_toroidal_sector_v052.py
python3 tests/solidcraft_direct_records/generate_conical_frustum_v052.py
python3 tests/solidcraft_direct_records/generate_spherical_octant_v052.py
SCT_PRISM_CURVE_CASE=rational_quadratic python3 tests/solidcraft_direct_records/generate_prism_curve_v052.py
SCT_PRISM_CURVE_CASE=polynomial_cubic python3 tests/solidcraft_direct_records/generate_prism_curve_v052.py
python3 tests/solidcraft_direct_records/generate_extended_v052.py
for case_id in \
    R1.6-half-cylinder \
    R1.7-rational-arc-prism \
    R1.8-polynomial-cubic-prism \
    R1.9-toroidal-sector \
    R1.10-conical-frustum \
    R1.11-spherical-octant \
    R1.13-pcurves-present \
    R1.13-pcurves-omitted \
    R1.14-tolerance-1e-9 \
    R1.14-tolerance-1e-8 \
    R1.14-tolerance-1e-6; do
    input="$out/$case_id.json"
    name=${input%.json}
    if solidcraft-cli run "$input" --results --allow-errors --json-out "$name.out.json" --validation each_feature >"$name.log" 2>&1; then
        printf 'completed: %s\n' "${input##*/}"
    else
        printf 'refused: %s\n' "${input##*/}"
    fi
    if [ -f "$name.sc" ]; then
        solidcraft-cli run "$name-reopen.json" --in "$name.sc" --results --allow-errors --json-out "$name-reopen.out.json" --validation each_feature >"$name-reopen.log" 2>&1 || true
    fi
done
solidcraft-cli run "$out/R1.6-half-cylinder-selections.json" --in "$out/R1.6-half-cylinder.sc" --results --allow-errors --json-out "$out/R1.6-half-cylinder-selections.out.json" --validation each_feature >"$out/R1.6-half-cylinder-selections.log" 2>&1
solidcraft-cli run "$out/R1.7-rational-arc-prism-selections.json" --in "$out/R1.7-rational-arc-prism.sc" --results --allow-errors --json-out "$out/R1.7-rational-arc-prism-selections.out.json" --validation each_feature >"$out/R1.7-rational-arc-prism-selections.log" 2>&1
solidcraft-cli run "$out/R1.8-polynomial-cubic-prism-selections.json" --in "$out/R1.8-polynomial-cubic-prism.sc" --results --allow-errors --json-out "$out/R1.8-polynomial-cubic-prism-selections.out.json" --validation each_feature >"$out/R1.8-polynomial-cubic-prism-selections.log" 2>&1
solidcraft-cli run "$out/R1.9-toroidal-sector-selections.json" --in "$out/R1.9-toroidal-sector.sc" --results --allow-errors --json-out "$out/R1.9-toroidal-sector-selections.out.json" --validation each_feature >"$out/R1.9-toroidal-sector-selections.log" 2>&1
solidcraft-cli run "$out/R1.10-conical-frustum-selections.json" --in "$out/R1.10-conical-frustum.sc" --results --allow-errors --json-out "$out/R1.10-conical-frustum-selections.out.json" --validation each_feature >"$out/R1.10-conical-frustum-selections.log" 2>&1
solidcraft-cli run "$out/R1.11-spherical-octant-selections.json" --in "$out/R1.11-spherical-octant.sc" --results --allow-errors --json-out "$out/R1.11-spherical-octant-selections.out.json" --validation each_feature >"$out/R1.11-spherical-octant-selections.log" 2>&1
SCT_DIRECT_RECORDS_OUT="$PWD/$out" freecadcmd --console tests/solidcraft_direct_records/read_step_probe.FCMacro >"$out/freecad-extended-step-readback.log" 2>&1
python3 tests/solidcraft_direct_records/verify_extended_v052.py
python3 tests/solidcraft_direct_records/verify_half_cylinder_v052.py
python3 tests/solidcraft_direct_records/verify_prism_curve_v052.py
python3 tests/solidcraft_direct_records/verify_toroidal_sector_v052.py
python3 tests/solidcraft_direct_records/verify_conical_frustum_v052.py
python3 tests/solidcraft_direct_records/verify_spherical_octant_v052.py
