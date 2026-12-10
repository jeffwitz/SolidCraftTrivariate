#!/usr/bin/env python3
"""Capture or verify the frozen FieldCraft campaign runtime environment.

This utility reads host, toolchain, build, executable, and input metadata only.
It never invokes a Rust solve or a G+Smo mechanics executable.
"""

from __future__ import annotations

import argparse
import copy
import json
import os
import platform
import re
import resource
import subprocess
import sys
import sysconfig
import tomllib
from pathlib import Path
from typing import Any

from campaign_environment_support import (
    canonical_bytes,
    cmake_build_record,
    command_output,
    effective_dynamic_libraries,
    executable_record,
    file_record,
    file_hash,
    frozen_production_state,
    git_source_record,
    git_value,
    parse_key_values,
    pinned_gismo_link,
    render,
    sha256,
    tool_record,
)


ROOT = Path(__file__).resolve().parents[3]
PROTOCOL_COMMIT = "17cb84e39a15d44f8fa58e248790ad2de18fdeba"
INPUT_REVISION = "8f9639ebc8ab888918dc3722b052476c25911287"
EXPECTED_RUSTC = "rustc 1.99.1 (58cf8f9c3 2026-10-13)"
EXPECTED_CARGO = "cargo 1.99.1 (5f94df478 2026-08-27)"
EXPECTED_GXX = "13.3.0"
EXPECTED_CMAKE = "cmake version 3.28.3"
EXPECTED_PYTHON = "3.12.3"
EXPECTED_NUMPY = "2.4.4"
EXPECTED_SCIPY = "1.17.1"
EXPECTED_GISMO = "0cf223f37f1ccb367dd7253937cee01c22ef881e"
EXPECTED_GSELASTICITY = "48967e96d7c38ec84df62f6cedae275c11a75570"
THREAD_CONTROLS = {
    "OMP_NUM_THREADS": "1",
    "OMP_DYNAMIC": "FALSE",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}
THREAD_ENVIRONMENT_KEYS = tuple(THREAD_CONTROLS) + ("RAYON_NUM_THREADS",)
BUILD_ENVIRONMENT_KEYS = (
    "RUSTFLAGS",
    "CARGO_ENCODED_RUSTFLAGS",
    "CARGO_BUILD_TARGET",
    "CARGO_PROFILE_RELEASE_LTO",
    "CARGO_PROFILE_RELEASE_CODEGEN_UNITS",
    "RUSTC_WRAPPER",
    "CC",
    "CXX",
    "CFLAGS",
    "CXXFLAGS",
    "LDFLAGS",
    "AR",
    "CMAKE_TOOLCHAIN_FILE",
)
RUST_EXECUTABLE_SHA256 = "55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
MAPPER_REPORT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
BOUNDARY_REPORT_SHA256 = "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524"
GEOMETRY_REPORT_SHA256 = "962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f"
PILOT_SEQUENCE_RELATIVE = "docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md"
PILOT_SEQUENCE_SHA256 = "f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b"
PILOT_COMPARATOR_RELATIVES = (
    "scripts/benchmarking/gismo_fieldcraft/compare_h0_pilot.py",
    "scripts/benchmarking/gismo_fieldcraft/h0_pilot_cli.py",
    "scripts/benchmarking/gismo_fieldcraft/h0_pilot_matrices.py",
    "scripts/benchmarking/gismo_fieldcraft/h0_pilot_provenance.py",
)
CAMPAIGN_ENVIRONMENT_SUPPORT_RELATIVE = (
    "scripts/benchmarking/gismo_fieldcraft/campaign_environment_support.py"
)
MANIFEST_INDEX_RELATIVE = "tests/references/gismo_elasticity/manifests/index.json"
GISMO_DRIVER_SOURCE_PATHS = (
    "tools/gismo/CMakeLists.txt",
    "tools/gismo/fieldcraft_elasticity.cpp",
    "tools/gismo/fieldcraft_elasticity_solver.cpp",
    "tools/gismo/fieldcraft_elasticity_internal.hpp",
    "tools/gismo/fieldcraft_pilot_authorization.cpp",
)
GISMO_SOURCE_BUILD_EXCLUDES = ("build/", "install/", "mapper-build/", "reader-build/", "reader-builds/", "gismo/", "optional/gsElasticity/")

sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
import audit_gismo_mapper  # noqa: E402
import verify_recipe_rebuild  # noqa: E402


def parse_cpuinfo() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for section in Path("/proc/cpuinfo").read_text().strip().split("\n\n"):
        values = {}
        for line in section.splitlines():
            if ":" in line:
                key, value = line.split(":", 1)
                values[key.strip()] = value.strip()
        if "processor" in values:
            records.append(
                {
                    key: values[key]
                    for key in (
                        "processor",
                        "vendor_id",
                        "cpu family",
                        "model",
                        "model name",
                        "stepping",
                        "microcode",
                    )
                    if key in values
                }
            )
    if not records:
        raise RuntimeError("could not read logical CPU identity records from /proc/cpuinfo")
    return records


def cpu_topology() -> dict[str, Any]:
    base = Path("/sys/devices/system/cpu")
    cpuinfo = parse_cpuinfo()
    processor_ids = sorted(int(record["processor"]) for record in cpuinfo)
    records = []
    for cpu in processor_ids:
        cpu_path = base / f"cpu{cpu}"
        topology_path = cpu_path / "topology"
        frequency_path = cpu_path / "cpufreq"
        values: dict[str, Any] = {"logical_cpu": cpu}
        for source, target in (
            (topology_path / "physical_package_id", "package_id"),
            (topology_path / "core_id", "core_id"),
            (cpu_path / "cpu_capacity", "kernel_capacity"),
            (frequency_path / "cpuinfo_max_freq", "maximum_frequency_khz"),
            (frequency_path / "scaling_driver", "scaling_driver"),
            (frequency_path / "scaling_governor", "scaling_governor"),
        ):
            values[target] = source.read_text().strip() if source.exists() else None
        records.append(values)
    capacities = [int(row["kernel_capacity"]) for row in records if row["kernel_capacity"] is not None]
    max_capacity = max(capacities) if capacities else None
    performance_ids = [row["logical_cpu"] for row in records if max_capacity is not None and row["kernel_capacity"] is not None and int(row["kernel_capacity"]) == max_capacity]
    unique_identity = []
    keys = ("vendor_id", "cpu family", "model", "model name", "stepping", "microcode")
    for record in cpuinfo:
        identity = {key: record[key] for key in keys if key in record}
        if identity not in unique_identity:
            unique_identity.append(identity)
    return {
        "logical_processor_count": len(cpuinfo),
        "cpu_identities": unique_identity,
        "kernel_capacity_semantics": "Linux cpu_capacity; highest observed value identifies highest-capacity CPUs",
        "highest_capacity_logical_cpu_ids": performance_ids,
        "logical_cpu_topology": records,
        "online_cpu_list": (base / "online").read_text().strip() if (base / "online").exists() else None,
    }


def os_release() -> dict[str, str]:
    path = Path("/etc/os-release")
    if not path.is_file():
        return {}
    values = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key] = value.strip().strip('"')
    return {key: values[key] for key in ("ID", "VERSION_ID", "PRETTY_NAME", "VERSION_CODENAME") if key in values}


def cgroup_limits() -> dict[str, Any]:
    relative = None
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::"):
            relative = line[3:]
            break
    base = Path("/sys/fs/cgroup") / (relative or "").lstrip("/")
    result: dict[str, Any] = {"cgroup_v2_relative_path": relative}
    for filename in ("memory.max", "pids.max", "cpu.max", "cpuset.cpus.effective"):
        path = base / filename
        result[filename] = path.read_text().strip() if path.is_file() else None
    return result


def memory_limits() -> dict[str, Any]:
    meminfo = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        match = re.match(r"^(MemTotal|SwapTotal):\s+(\d+)\s+kB$", line)
        if match:
            meminfo[match.group(1)] = int(match.group(2)) * 1024
    return {
        "host_total_bytes": meminfo.get("MemTotal"),
        "host_swap_total_bytes": meminfo.get("SwapTotal"),
    }


def limit_value(value: int) -> int | str:
    return "unlimited" if value == resource.RLIM_INFINITY else int(value)


def process_limits() -> dict[str, Any]:
    limits: dict[str, Any] = {}
    for name in (
        "RLIMIT_NPROC",
        "RLIMIT_STACK",
        "RLIMIT_AS",
        "RLIMIT_NOFILE",
        "RLIMIT_CORE",
    ):
        if hasattr(resource, name):
            soft, hard = resource.getrlimit(getattr(resource, name))
            limits[name] = {"soft": limit_value(soft), "hard": limit_value(hard)}
    kernel = {}
    for name in ("threads-max", "pid_max"):
        path = Path("/proc/sys/kernel") / name
        kernel[name] = int(path.read_text().strip()) if path.is_file() else None
    return {
        "rlimits": limits,
        "kernel_limits": kernel,
        "cgroup_limits": cgroup_limits(),
    }


def thread_controls() -> dict[str, Any]:
    actual = {name: os.environ.get(name) for name in THREAD_ENVIRONMENT_KEYS}
    return {
        "protocol_required": THREAD_CONTROLS,
        "observed_environment": actual,
        "protocol_values_match": all(actual.get(name) == value for name, value in THREAD_CONTROLS.items()),
    }


def python_numeric_build() -> dict[str, Any]:
    import numpy
    import scipy

    return {
        "implementation": platform.python_implementation(),
        "version": platform.python_version(),
        "executable": str(Path(sys.executable).resolve()),
        "compiler": platform.python_compiler(),
        "sysconfig": {name: sysconfig.get_config_var(name) for name in ("CC", "CFLAGS", "LDFLAGS", "SOABI", "MULTIARCH")},
        "numpy": {
            "version": numpy.__version__,
            "build_configuration": numpy.show_config(mode="dicts"),
        },
        "scipy": {
            "version": scipy.__version__,
            "build_configuration": scipy.show_config(mode="dicts"),
        },
    }


def fixed_input_paths(root: Path) -> tuple[str, ...]:
    fixed = [
        "Cargo.toml",
        "Cargo.lock",
        "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md",
        PILOT_SEQUENCE_RELATIVE,
        "docs/results/fieldcraft-compact-current-oracle.json",
        "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json",
        "tests/references/gismo_elasticity/requirements-oracle.lock",
        "tests/references/gismo_elasticity/python-version.txt",
        "tests/references/gismo_elasticity/oracle_environment.json",
        MANIFEST_INDEX_RELATIVE,
        "tests/references/gismo_elasticity/gismo_mapper_audit.json",
        "tests/references/gismo_elasticity/boundary_load_audit.json",
        "tests/references/gismo_elasticity/prerun_recipe_rebuild.json",
        "scripts/benchmarking/gismo_fieldcraft/manifest.py",
        "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py",
        CAMPAIGN_ENVIRONMENT_SUPPORT_RELATIVE,
        "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
        "scripts/benchmarking/gismo_fieldcraft/audit_gismo_mapper.py",
        "scripts/benchmarking/gismo_fieldcraft/audit_boundary_loads.py",
        "tests/references/gismo_elasticity/oracle.py",
        "tests/references/gismo_elasticity/scipy_oracle.py",
        "examples/gismo_fieldcraft_h0_assembly.rs",
        *GISMO_DRIVER_SOURCE_PATHS,
    ]
    comparator_paths = tuple(root / relative for relative in PILOT_COMPARATOR_RELATIVES)
    comparator_presence = tuple(path.exists() for path in comparator_paths)
    if any(comparator_presence) and not all(comparator_presence):
        raise ValueError("pilot comparator source set is incomplete")
    if all(comparator_presence):
        for path in comparator_paths:
            if not path.is_file():
                raise ValueError(f"pilot comparator path is not a regular file: {path}")
        fixed.extend(PILOT_COMPARATOR_RELATIVES)
    return tuple(fixed)


def input_hashes(root: Path) -> dict[str, Any]:
    fixed = fixed_input_paths(root)
    files = {path: file_hash(root / path) for path in fixed}
    if files[PILOT_SEQUENCE_RELATIVE] != PILOT_SEQUENCE_SHA256:
        raise ValueError("frozen h0 pilot sequence SHA differs from protocol")
    recipe_models = {}
    for case, (
        recipe,
        model,
        expected_recipe,
        expected_model,
    ) in verify_recipe_rebuild.CASES.items():
        recipe_hash, model_hash = file_hash(root / recipe), file_hash(root / model)
        if recipe_hash != expected_recipe or model_hash != expected_model:
            raise ValueError(f"frozen recipe/model input hash mismatch for {case}")
        recipe_models[case] = {"recipe_sha256": recipe_hash, "model_sha256": model_hash}
    manifest_index = json.loads((root / MANIFEST_INDEX_RELATIVE).read_bytes())
    manifest_files = {}
    for entry in manifest_index["entries"]:
        path = entry["path"]
        digest = file_hash(root / "tests/references/gismo_elasticity/manifests" / path)
        if digest != entry["manifest_sha256"]:
            raise ValueError(f"neutral manifest hash differs from frozen index: {path}")
        manifest_files[path] = digest
    if sha256((root / MANIFEST_INDEX_RELATIVE).read_bytes()) != MANIFEST_INDEX_SHA256:
        raise ValueError("frozen neutral manifest index SHA differs from protocol")
    return {
        "repository_files": files,
        "five_recipe_and_model_pairs": recipe_models,
        "fifteen_neutral_manifests": manifest_files,
    }


def capture_rust_toolchain(root: Path) -> dict[str, Any]:
    rust_release = tomllib.loads((root / "Cargo.toml").read_text()).get("profile", {}).get("release", {})
    rustup = tool_record("rustup", ["--version"])
    paths = {name: Path(command_output([rustup["path"], "which", name])) for name in ("rustc", "cargo")}
    records = {}
    for name, version_arg in (("rustc", "-Vv"), ("cargo", "-V")):
        path = paths[name].resolve(strict=True)
        records[name] = {
            "path": str(path),
            "sha256": file_hash(path),
            "version": command_output([str(path), version_arg]),
        }
    return {
        "rustup": rustup,
        "rustc": records["rustc"],
        "cargo": records["cargo"],
        "release_profile": rust_release,
    }


def capture_cpp_toolchain(paths: dict[str, Path]) -> dict[str, Any]:
    gxx = tool_record("g++", ["--version"])
    cxx = tool_record("c++", ["--version"])
    cmake = tool_record("cmake", ["--version"])
    mapper_args = argparse.Namespace(
        binary=paths["mapper_binary"],
        gismo_source=paths["gismo_source"],
        gselasticity_source=paths["gsElasticity_source"],
        gismo_build=paths["gismo_build"],
        gismo_install=paths["gismo_install"],
    )
    pinned_build = audit_gismo_mapper.verify_pinned_build(mapper_args)
    main_cache = parse_key_values((paths["gismo_build"] / "CMakeCache.txt").read_text())
    mapper_cache = parse_key_values((paths["mapper_build"] / "CMakeCache.txt").read_text())
    campaign_cache = parse_key_values((paths["gismo_campaign_build"] / "CMakeCache.txt").read_text())
    compiler_details = {
        "gnu_gxx": gxx,
        "cmake_cxx_compiler": executable_record(Path(main_cache["CMAKE_CXX_COMPILER"])),
        "audit_utility_cxx_compiler": executable_record(Path(mapper_cache["CMAKE_CXX_COMPILER"])),
        "campaign_driver_cxx_compiler": executable_record(Path(campaign_cache["CMAKE_CXX_COMPILER"])),
        "cxx_command": cxx,
        "cmake": cmake,
    }
    expected_campaign_source = (paths["repository_root"] / "tools/gismo").resolve(strict=True)
    campaign_build = cmake_build_record(
        paths["gismo_campaign_build"],
        compiler_details["campaign_driver_cxx_compiler"],
        expected_source=expected_campaign_source,
        target="fieldcraft_elasticity",
    )
    campaign_binary = paths["gismo_campaign_binary"].resolve(strict=True)
    campaign_build_root = paths["gismo_campaign_build"].resolve(strict=True)
    try:
        campaign_binary.relative_to(campaign_build_root)
        campaign_binary_in_build_tree = True
    except ValueError:
        campaign_binary_in_build_tree = False
    campaign_settings = campaign_build["settings"]
    gs_elasticity_path = campaign_settings.get("GS_ELASTICITY_SOURCE_DIR")
    campaign_gs_elasticity_matches = bool(gs_elasticity_path) and Path(gs_elasticity_path).resolve(strict=True) == paths["gsElasticity_source"]
    campaign_release_configuration_matches = campaign_settings["CMAKE_BUILD_TYPE"] == "Release" and campaign_settings["CMAKE_CXX_FLAGS"] == "" and campaign_settings["CMAKE_CXX_FLAGS_RELEASE"] == "-O3 -DNDEBUG"
    campaign_runtime_libraries = effective_dynamic_libraries(campaign_binary, paths["gismo_install"])
    return {
        "gxx_version": command_output([gxx["path"], "-dumpfullversion", "-dumpversion"]),
        "cmake_version": cmake["version"].splitlines()[0],
        "compiler_details": compiler_details,
        "main_build": cmake_build_record(paths["gismo_build"], compiler_details["cmake_cxx_compiler"]),
        "mapper_build": cmake_build_record(paths["mapper_build"], compiler_details["audit_utility_cxx_compiler"]),
        "campaign_driver_build": campaign_build,
        "expected_campaign_source_directory": str(expected_campaign_source),
        "campaign_binary_in_build_tree": campaign_binary_in_build_tree,
        "campaign_gs_elasticity_source_matches": campaign_gs_elasticity_matches,
        "campaign_release_configuration_matches": campaign_release_configuration_matches,
        "campaign_runtime_libraries": campaign_runtime_libraries,
        "pinned_build": pinned_build,
    }


def capture_sources(root: Path, gismo: Path, gselasticity: Path) -> dict[str, Any]:
    production = frozen_production_state(root, INPUT_REVISION)
    frozen_tree = {name: git_value(root, "rev-parse", f"{INPUT_REVISION}:{name}") for name in ("src", "plugins")}
    frozen_tree["Cargo.lock"] = git_value(root, "rev-parse", f"{INPUT_REVISION}:Cargo.lock")
    sources = {
        "rust_campaign_driver": git_source_record(root, GISMO_DRIVER_SOURCE_PATHS),
        "gismo": git_source_record(gismo, exclude_paths=GISMO_SOURCE_BUILD_EXCLUDES),
        "gsElasticity": git_source_record(gselasticity),
    }
    eigen = gismo / "external/gsEigen"
    if eigen.is_dir():
        sources["gsEigen_submodule"] = git_source_record(eigen)
    else:
        sources["gsEigen_submodule"] = {"present": False}
    nested_clone = gismo / "gismo"
    if (nested_clone / ".git").exists():
        sources["unselected_nested_gismo_checkout"] = git_source_record(
            nested_clone,
            exclude_paths=("optional/gsElasticity/",),
        )
    else:
        sources["unselected_nested_gismo_checkout"] = {"present": False}
    return {
        "production_clean": production["worktree_clean_against_frozen_revision"],
        "production_state": production,
        "frozen_tree": frozen_tree,
        "external_sources": sources,
    }


def capture_inputs_and_executables(root: Path, paths: dict[str, Path], pinned_build: dict[str, Any]) -> dict[str, Any]:
    inputs = input_hashes(root)
    expected = {
        "tests/references/gismo_elasticity/manifests/index.json": MANIFEST_INDEX_SHA256,
        "tests/references/gismo_elasticity/gismo_mapper_audit.json": MAPPER_REPORT_SHA256,
        "tests/references/gismo_elasticity/boundary_load_audit.json": BOUNDARY_REPORT_SHA256,
        "docs/results/fieldcraft-compact-current-oracle.json": GEOMETRY_REPORT_SHA256,
    }
    for name, digest in expected.items():
        if inputs["repository_files"][name] != digest:
            raise ValueError(f"frozen pre-run evidence hash mismatch: {name}")
    rust = executable_record(paths["rust_binary"])
    rust_h0_assembly = executable_record(paths["rust_h0_assembly_binary"])
    gismo_campaign = executable_record(paths["gismo_campaign_binary"])
    mapper = executable_record(paths["mapper_binary"])
    surface = executable_record(paths["surface_binary"])
    if rust["sha256"] != RUST_EXECUTABLE_SHA256:
        raise ValueError("Rust executable differs from the frozen recipe-rebuild gate binary")
    if mapper["sha256"] != pinned_build["mapper_binary_sha256"]:
        raise ValueError("G+Smo mapper binary hash differs from its pinned build audit")
    if surface["sha256"] != "674bffc242f73fce55bdb09e3e0d86c623dd35592a95d7f8b9c04d0d66d7f6d4":
        raise ValueError("G+Smo surface integral binary differs from its frozen geometry audit")
    result = {
        "inputs": inputs,
        "rust_executable": rust,
        "rust_h0_assembly_executable": rust_h0_assembly,
        "gismo_campaign_executable": gismo_campaign,
        "mapper_executable": mapper,
        "surface_executable": surface,
    }
    return result


def capture_host() -> dict[str, Any]:
    try:
        affinity = sorted(os.sched_getaffinity(0))
    except AttributeError:
        affinity = []
    topology = cpu_topology()
    high_capacity = set(topology["highest_capacity_logical_cpu_ids"])
    protocol_affinity = {
        "current_process_allowed_logical_cpu_ids": affinity,
        "one_highest_capacity_logical_cpu_pinned": len(affinity) == 1 and affinity[0] in high_capacity,
        "required_policy": "pin both benchmark executables to one physical highest-capacity core or one homogeneous core class",
    }
    return {
        "operating_system": {
            "distribution": os_release(),
            "kernel": platform.uname()._asdict(),
            "libc": platform.libc_ver(),
            "architecture": platform.machine(),
        },
        "cpu": topology,
        "cpu_affinity": protocol_affinity,
        "clock_governor": {
            "per_logical_cpu": {str(row["logical_cpu"]): row["scaling_governor"] for row in topology["logical_cpu_topology"]},
            "unique_values": sorted({row["scaling_governor"] for row in topology["logical_cpu_topology"] if row["scaling_governor"] is not None}),
        },
        "memory": memory_limits(),
        "process_thread_limits": process_limits(),
        "thread_environment": thread_controls(),
        "compiler_build_environment_variables": {name: os.environ.get(name) for name in BUILD_ENVIRONMENT_KEYS},
    }


def expected_toolchain_pins(
    rust: dict[str, Any],
    cpp: dict[str, Any],
    python: dict[str, Any],
    executables: dict[str, Any],
    host: dict[str, Any],
    sources: dict[str, Any],
) -> dict[str, bool]:
    settings = cpp["main_build"]["settings"]
    release_flags_match = (
        settings["CMAKE_BUILD_TYPE"] == "Release"
        and settings["CMAKE_CXX_FLAGS"] == ""
        and settings["CMAKE_CXX_FLAGS_RELEASE"] == "-O3 -DNDEBUG"
        and settings["GISMO_OPTIONAL"] == "gsElasticity"
        and settings["GISMO_OPTIONAL_HEAD"] == "OFF"
        and settings["GISMO_WITH_OPENMP"] == "OFF"
        and settings["GISMO_WITH_PARDISO"] == "OFF"
    )
    rust_flags_match = (
        all(
            host["compiler_build_environment_variables"].get(name) is None
            for name in (
                "RUSTFLAGS",
                "CARGO_ENCODED_RUSTFLAGS",
                "CARGO_PROFILE_RELEASE_LTO",
                "CARGO_PROFILE_RELEASE_CODEGEN_UNITS",
            )
        )
        and not rust["release_profile"]
    )
    return {
        "rustc": rust["rustc"]["version"].splitlines()[0] == EXPECTED_RUSTC,
        "cargo": rust["cargo"]["version"] == EXPECTED_CARGO,
        "gnu_gxx": cpp["gxx_version"] == EXPECTED_GXX,
        "cmake": cpp["cmake_version"] == EXPECTED_CMAKE,
        "python": python["version"] == EXPECTED_PYTHON,
        "numpy": python["numpy"]["version"] == EXPECTED_NUMPY,
        "scipy": python["scipy"]["version"] == EXPECTED_SCIPY,
        "gismo": cpp["pinned_build"]["gismo_source_sha"] == EXPECTED_GISMO,
        "gsElasticity": cpp["pinned_build"]["gselasticity_source_sha"] == EXPECTED_GSELASTICITY,
        "gismo_release_build_flags_and_configuration": release_flags_match,
        "rust_default_release_profile_without_overrides": rust_flags_match,
        "rust_binary": executables["rust_executable"]["sha256"] == RUST_EXECUTABLE_SHA256,
        "rust_h0_assembly_binary_recorded": bool(executables.get("rust_h0_assembly_executable", {}).get("sha256")),
        "gismo_campaign_binary_recorded": bool(executables.get("gismo_campaign_executable", {}).get("sha256")),
        "gismo_campaign_build_source_matches": cpp["campaign_driver_build"]["source_directory"] == cpp["expected_campaign_source_directory"],
        "gismo_campaign_gs_elasticity_source_matches": cpp["campaign_gs_elasticity_source_matches"],
        "gismo_campaign_release_configuration_matches": cpp["campaign_release_configuration_matches"],
        "gismo_campaign_driver_uses_pinned_gnu_compiler": cpp["compiler_details"]["campaign_driver_cxx_compiler"]["sha256"] == cpp["compiler_details"]["gnu_gxx"]["sha256"],
        "gismo_campaign_binary_built_in_pinned_build": cpp["campaign_binary_in_build_tree"],
        "gismo_campaign_runtime_libraries_pinned": cpp["campaign_runtime_libraries"]["pinned_gismo_library_match"],
        "rust_production_source_matches_frozen_revision": sources["production_clean"],
        "rust_campaign_driver_sources_clean": sources["external_sources"]["rust_campaign_driver"]["source_worktree_clean"],
        "gismo_source_clean": sources["external_sources"]["gismo"]["source_worktree_clean"],
        "gsElasticity_source_clean": sources["external_sources"]["gsElasticity"]["source_worktree_clean"],
        "gsEigen_source_clean": sources["external_sources"]["gsEigen_submodule"].get("source_worktree_clean", False),
    }


def readiness_blockers(
    production_clean: bool,
    pins: dict[str, bool],
    rust_h0_assembly_binary: Path | None,
    gismo_campaign_binary: Path | None,
    pilot_sequence_sha256: str | None,
) -> list[str]:
    blockers = []
    if not production_clean:
        blockers.append("Rust production source or Cargo.lock differs from frozen revision")
    if not all(pins.values()):
        blockers.append("one or more compiler/runtime/build settings differ from protocol pins")
    if rust_h0_assembly_binary is None:
        blockers.append("no Rust h0 K/F assembly adapter is pinned")
    if gismo_campaign_binary is None:
        blockers.append("no G+Smo campaign mechanics executable is pinned; available G+Smo binaries are audit-only")
    if pilot_sequence_sha256 != PILOT_SEQUENCE_SHA256:
        blockers.append("frozen h0 pilot sequence is missing or differs from its protocol SHA")
    return blockers


def resolve_capture_paths(args: argparse.Namespace, root: Path) -> dict[str, Path]:
    return {
        "repository_root": root,
        "rust_binary": args.rust_binary.resolve(strict=True),
        "rust_h0_assembly_binary": args.rust_h0_assembly_binary.resolve(strict=True),
        "gismo_campaign_binary": args.gismo_campaign_binary.resolve(strict=True),
        "mapper_binary": args.mapper_binary.resolve(strict=True),
        "surface_binary": args.surface_binary.resolve(strict=True),
        "gismo_source": args.gismo_source.resolve(strict=True),
        "gsElasticity_source": args.gselasticity_source.resolve(strict=True),
        "gismo_build": args.gismo_build.resolve(strict=True),
        "mapper_build": args.mapper_build.resolve(strict=True),
        "gismo_campaign_build": args.gismo_campaign_build.resolve(strict=True),
        "gismo_install": args.gismo_install.resolve(strict=True),
    }


def collect_capture_context(root: Path, paths: dict[str, Path]) -> dict[str, Any]:
    rust = capture_rust_toolchain(root)
    cpp = capture_cpp_toolchain(paths)
    python = python_numeric_build()
    host = capture_host()
    sources = capture_sources(root, paths["gismo_source"], paths["gsElasticity_source"])
    inputs_exes = capture_inputs_and_executables(root, paths, cpp["pinned_build"])
    pins = expected_toolchain_pins(rust, cpp, python, inputs_exes, host, sources)
    sequence_sha = inputs_exes["inputs"]["repository_files"][PILOT_SEQUENCE_RELATIVE]
    blockers = readiness_blockers(
        sources["production_clean"],
        pins,
        paths["rust_h0_assembly_binary"],
        paths["gismo_campaign_binary"],
        sequence_sha,
    )
    return {
        "rust": rust,
        "cpp": cpp,
        "python": python,
        "host": host,
        "sources": sources,
        "inputs_exes": inputs_exes,
        "pins": pins,
        "sequence_sha": sequence_sha,
        "blockers": blockers,
    }


def build_campaign_executables(paths: dict[str, Path], context: dict[str, Any]) -> dict[str, Any]:
    inputs_exes = context["inputs_exes"]
    cpp = context["cpp"]
    return {
        "rust_cli": inputs_exes["rust_executable"],
        "rust_h0_assembly_driver": inputs_exes["rust_h0_assembly_executable"],
        "gismo_campaign_mechanics_driver": {
            **inputs_exes["gismo_campaign_executable"],
            "build_directory": str(paths["gismo_campaign_build"]),
            "build_source_directory": cpp["campaign_driver_build"]["source_directory"],
            "effective_dynamic_libraries": cpp["campaign_runtime_libraries"],
        },
        "gismo_campaign_driver_status": "binary, CMake build and runtime library identities recorded; readiness remains subject to all pins",
    }


def build_campaign_readiness(context: dict[str, Any]) -> dict[str, Any]:
    host, pins = context["host"], context["pins"]
    sequence_sha, blockers = context["sequence_sha"], context["blockers"]
    return {
        "environment_capture_complete": True,
        "frozen_toolchain_pins_match": all(pins.values()),
        "pilot_sequence_frozen": sequence_sha == PILOT_SEQUENCE_SHA256,
        "pilot_sequence_sha256": sequence_sha,
        "ambient_affinity_matches_protocol": host["cpu_affinity"]["one_highest_capacity_logical_cpu_pinned"],
        "ambient_thread_variables_match_protocol": host["thread_environment"]["protocol_values_match"],
        "process_local_wrapper_policy_recorded": True,
        "process_local_wrapper_verified_by_no_solve_test": True,
        "gismo_campaign_driver_hash_recorded": True,
        "rust_h0_assembly_driver_hash_recorded": True,
        "h0_pilot_authorized": False,
        "corpus_campaign_ready": False,
        "blockers": blockers,
        "note": "This snapshot records ambient host state. The wrapper applies runtime settings to child processes only and does not authorize or start a FieldCraft pilot.",
    }


def build_report(root: Path, paths: dict[str, Path], context: dict[str, Any]) -> dict[str, Any]:
    rust, cpp, python, host = (context[name] for name in ("rust", "cpp", "python", "host"))
    sources, inputs_exes, pins = (context[name] for name in ("sources", "inputs_exes", "pins"))
    sequence_sha, blockers = context["sequence_sha"], context["blockers"]
    library = (paths["gismo_install"] / "lib/libgismo.so.26.9.0").resolve(strict=True)
    pkg_config = paths["gismo_install"] / "lib/pkgconfig/gismo.pc"
    report: dict[str, Any] = {
        "schema": "fieldcraft_campaign_environment_v1",
        "qualification": "read_only_pre_run_environment_capture; no_fieldcraft_mechanics_assembly_or_solve",
        "frozen_protocol_commit": PROTOCOL_COMMIT,
        "frozen_input_revision": INPUT_REVISION,
        "protocol_sha256": file_hash(root / "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md"),
        "capture_paths": {
            "repository_root": str(root),
            "gismo_source": str(paths["gismo_source"]),
            "gsElasticity_source": str(paths["gsElasticity_source"]),
            "gismo_build": str(paths["gismo_build"]),
            "gismo_audit_build": str(paths["mapper_build"]),
            "gismo_campaign_build": str(paths["gismo_campaign_build"]),
            "gismo_install": str(paths["gismo_install"]),
        },
        **host,
        "toolchains": {
            "rustc": rust["rustc"],
            "cargo": rust["cargo"],
            "rustup": rust["rustup"],
            "rust_release_profile": rust["release_profile"],
            "rust_build_command": "cargo build --release --locked --offline --bin solidcraft-trivariate",
            "cxx_and_cmake": cpp["compiler_details"],
            "gismo_build": cpp["main_build"],
            "gismo_audit_utility_build": cpp["mapper_build"],
            "gismo_campaign_driver_build": cpp["campaign_driver_build"],
            "python_numeric_runtime": python,
            "expected_protocol_pins_match": pins,
        },
        "pinned_sources": {
            **sources["external_sources"],
            "rust_production_matches_frozen_revision": sources["production_clean"],
            "rust_production_worktree_state": sources["production_state"],
            "rust_frozen_git_tree_ids": sources["frozen_tree"],
        },
        "gismo_installed_artifacts": {
            "gismo_version": cpp["pinned_build"]["gismo_version"],
            "configuration": cpp["pinned_build"]["configuration"],
            "gismo_library": file_record(library),
            "pkg_config": {
                "path": str(pkg_config.resolve()),
                "sha256": file_hash(pkg_config),
            },
            "gismo_cmake_cache_sha256": cpp["pinned_build"]["cmake_cache_sha256"],
            "surface_integral_utility_resolved_gismo_link": pinned_gismo_link(paths["surface_binary"], paths["gismo_install"]),
        },
        "campaign_executables": build_campaign_executables(paths, context),
        "read_only_audit_executables": {
            "native_gismo_mapper": inputs_exes["mapper_executable"],
            "native_gismo_surface_integral": inputs_exes["surface_executable"],
        },
        "input_hashes": inputs_exes["inputs"],
        "pre_run_evidence_sha256": {
            "mapper_audit": MAPPER_REPORT_SHA256,
            "support_load_audit": BOUNDARY_REPORT_SHA256,
            "independent_geometry_oracle": GEOMETRY_REPORT_SHA256,
        },
        "process_local_protocol_wrapper": {
            "path": "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
            "sha256": file_hash(root / "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"),
            "thread_controls": THREAD_CONTROLS,
            "cpu_policy": "select one available CPU from the highest-capacity class in the frozen host record",
            "host_governor_changes": False,
        },
        "campaign_readiness": build_campaign_readiness(context),
        "fieldcraft_mechanics_assembled_or_solved": False,
    }
    report["manifest_sha256"] = sha256(canonical_bytes(report))
    return report


def capture(args: argparse.Namespace) -> dict[str, Any]:
    root = args.root.resolve()
    paths = resolve_capture_paths(args, root)
    context = collect_capture_context(root, paths)
    return build_report(root, paths, context)


def _environment_comparison_bytes(report: dict[str, Any]) -> bytes:
    comparable = copy.deepcopy(report)
    comparable.pop("manifest_sha256", None)
    rust_source = comparable.get("pinned_sources", {}).get("rust_campaign_driver", {})
    if isinstance(rust_source, dict):
        rust_source.pop("head", None)
    return canonical_bytes(comparable)


def verify_match(expected: dict[str, Any], current: dict[str, Any]) -> None:
    """Compare captured inputs while allowing later evidence-only Git commits.

    The root commit SHA is informational: exact campaign input files, the
    frozen production tree, binary hashes and external source SHAs remain
    compared. The final authorization is necessarily committed after capture.
    """
    if _environment_comparison_bytes(expected) != _environment_comparison_bytes(current):
        expected_sha = expected.get("manifest_sha256", "missing")
        current_sha = current.get("manifest_sha256", "missing")
        raise ValueError(f"environment differs from frozen manifest: expected {expected_sha}, current {current_sha}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="mode", required=True)
    for mode in ("capture", "check"):
        command = subparsers.add_parser(mode)
        command.add_argument("--root", type=Path, default=ROOT)
        command.add_argument("--rust-binary", type=Path, required=True)
        command.add_argument("--rust-h0-assembly-binary", type=Path, required=True)
        command.add_argument("--mapper-binary", type=Path, required=True)
        command.add_argument("--surface-binary", type=Path, required=True)
        command.add_argument("--gismo-source", type=Path, required=True)
        command.add_argument("--gselasticity-source", type=Path, required=True)
        command.add_argument("--gismo-build", type=Path, required=True)
        command.add_argument("--mapper-build", type=Path, required=True)
        command.add_argument("--gismo-campaign-build", type=Path, required=True)
        command.add_argument("--gismo-install", type=Path, required=True)
        command.add_argument("--gismo-campaign-binary", type=Path, required=True)
        command.add_argument("--manifest", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    report = capture(args)
    manifest_path = args.manifest if args.manifest.is_absolute() else args.root / args.manifest
    if args.mode == "capture":
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_bytes(render(report))
        print(f"captured sha256={report['manifest_sha256']} campaign_launch_allowed=false path={manifest_path}")
        return 0
    expected = json.loads(manifest_path.read_bytes())
    try:
        verify_match(expected, report)
    except ValueError as error:
        raise SystemExit(str(error)) from error
    print(f"verified sha256={report['manifest_sha256']} campaign_launch_allowed=false path={manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
