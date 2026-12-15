"""Bundle the Linux desktop launcher with native mechanics, optional adapters and a sample design."""
import argparse
import json
from pathlib import Path
import tarfile
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]


def bundle(package, kernel, helper, notices, dependency_licenses, output):
    with ZipFile(package) as archive:
        manifest = json.loads(archive.read("plugin.json"))
    stem = f"solidcraft-trivariate-{manifest['version']}"
    files = {
        package: f"{stem}.zip",
        kernel: "target/release/solidcraft-trivariate",
        helper: "target/release/fieldcraft-iga-archive-bridge",
        ROOT / "plugins/solidcraft-trivariate/README.md": "README.md",
        dependency_licenses: "notices/fieldcraft/THIRD-PARTY-LICENSES.txt",
        ROOT / "docs/capabilities/desktop-native-simulation-companion.md": "SIMULATION.md",
        ROOT / "scripts/launch_simulation_kit.sh": "Lancer-SolidCraft.sh",
    }
    for name in ("LICENSE", "RUST-NOTICES.txt", "THIRD-PARTY-NOTICES.md"):
        files[ROOT / name] = f"notices/trivariate/{name}"
    for executable in ("solve_polynomial_native", "physical-grid-cells", "prepare_regular_parents"):
        files[kernel.parent / "examples" / executable] = "target/release/examples/" + executable
    for name in ("common_job", "export_mesh", "native_geometry", "native_cells", "supports"):
        rel = f"tools/mfem/{name}.py"
        files[ROOT / rel] = rel
    for module in ("physical_grid", "physical_thb", "physical_hierarchy", "physical_adapt", "physical_indicator", "physical_thb_integration", "physical_thb_space", "physical_action", "physical_prisms", "physical_multigrid", "sparse_spd", "affine_space", "trace_kernel", "trace_lift", "trace_jets", "network_field"):
        rel = f"scripts/experiments/{module}.py"
        files[ROOT / rel] = rel
    for rel in ("scripts/physical_desktop.py", "scripts/native_analysis/traction_jump.py",
                "scripts/solidcraft_compact_desktop.py", "scripts/solidcraft_compact_profile.py",
                "scripts/open_matched_bracket.py", "scripts/native_simulation_bridge.py",
                "scripts/solve_native.py", "scripts/native_analysis/resolve_job.py",
                "scripts/native_fieldcraft_archive.py", "scripts/native_result_view.py", "scripts/native_analysis/sample_nodal_fields.py",
                "plugins/solidcraft-trivariate/tests/ribbon-bracket-matched.sc",
                "plugins/solidcraft-trivariate/tests/ribbon-bracket-design.sc",
                "plugins/solidcraft-trivariate/tests/companion-bracket/trivariate-model-1.json",
                "scripts/fieldcraft_iga_bridge.py", "plugins/solidcraft-trivariate/tests/ribbon-bracket.sc",
                "docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.recipe.json",
                "plugins/solidcraft-trivariate/examples/fieldcraft_bracket_hex_pa5.json"):
        files[ROOT / rel] = rel
    for name in ("LICENSE-MIT", "LICENSE-APACHE", "ATTRIBUTION.md", "NOTICE"):
        files[notices / name] = f"notices/fieldcraft/{name}"
    output.mkdir(parents=True, exist_ok=True)
    target = output / f"{stem}-linux-x86_64.tar.gz"
    with tarfile.open(target, "w:gz") as archive:
        for source, destination in files.items():
            archive.add(source.resolve(strict=True), f"{stem}/{destination}", recursive=False)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("package", "kernel", "helper", "notices", "dependency_licenses", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(bundle(args.package, args.kernel, args.helper, args.notices, args.dependency_licenses, args.output))
