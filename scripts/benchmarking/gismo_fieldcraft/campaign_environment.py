#!/usr/bin/env python3
"""Capture or verify the frozen FieldCraft campaign runtime environment.

This utility reads host, toolchain, build, executable, and input metadata only.
It never invokes a Rust solve or a G+Smo mechanics executable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import resource
import shutil
import subprocess
import sys
import sysconfig
import tomllib
from pathlib import Path
from typing import Any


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
    "RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_TARGET", "CARGO_PROFILE_RELEASE_LTO",
    "CARGO_PROFILE_RELEASE_CODEGEN_UNITS", "RUSTC_WRAPPER", "CC", "CXX", "CFLAGS", "CXXFLAGS",
    "LDFLAGS", "AR", "CMAKE_TOOLCHAIN_FILE",
)
RUST_EXECUTABLE_SHA256 = "55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8"
MANIFEST_INDEX_SHA256 = "79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7"
MAPPER_REPORT_SHA256 = "df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a"
BOUNDARY_REPORT_SHA256 = "de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524"
GEOMETRY_REPORT_SHA256 = "962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f"

sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
import audit_gismo_mapper  # noqa: E402
import verify_recipe_rebuild  # noqa: E402


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def file_hash(path: Path) -> str:
    if not path.is_file():
        raise FileNotFoundError(path)
    return sha256(path.read_bytes())


def command_output(argv: list[str]) -> str:
    return subprocess.check_output(argv, text=True, stderr=subprocess.STDOUT).strip()


def executable_record(path: Path) -> dict[str, Any]:
    resolved = path.resolve(strict=True)
    return {"path": str(resolved), "sha256": file_hash(resolved), "size_bytes": resolved.stat().st_size}


def tool_record(command: str, version_args: list[str]) -> dict[str, Any]:
    found = shutil.which(command)
    if found is None:
        raise FileNotFoundError(f"required tool {command!r} is not on PATH")
    resolved = Path(found).resolve(strict=True)
    return {
        "path": str(resolved),
        "sha256": file_hash(resolved),
        "version": command_output([str(resolved), *version_args]),
    }


def parse_key_values(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in text.splitlines():
        match = re.match(r"^([^:=]+):[^=]*=(.*)$", line)
        if match:
            result[match.group(1)] = match.group(2).strip()
    return result


def git_value(path: Path, *args: str) -> str:
    return command_output(["git", "-C", str(path), *args])


def git_source_record(path: Path) -> dict[str, Any]:
    head = git_value(path, "rev-parse", "HEAD")
    status = git_value(path, "status", "--porcelain", "--untracked-files=no")
    diff = subprocess.check_output(["git", "-C", str(path), "diff", "--binary", "HEAD"])
    return {
        "path": str(path.resolve()),
        "head": head,
        "tracked_worktree_clean": not bool(status),
        "tracked_status_sha256": sha256(status.encode("utf-8")),
        "tracked_diff_sha256": sha256(diff),
    }


def parse_cpuinfo() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for section in Path("/proc/cpuinfo").read_text().strip().split("\n\n"):
        values = {}
        for line in section.splitlines():
            if ":" in line:
                key, value = line.split(":", 1)
                values[key.strip()] = value.strip()
        if "processor" in values:
            records.append({
                key: values[key]
                for key in ("processor", "vendor_id", "cpu family", "model", "model name", "stepping", "microcode")
                if key in values
            })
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
    performance_ids = [
        row["logical_cpu"]
        for row in records
        if max_capacity is not None and row["kernel_capacity"] is not None
        and int(row["kernel_capacity"]) == max_capacity
    ]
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
    return {"host_total_bytes": meminfo.get("MemTotal"), "host_swap_total_bytes": meminfo.get("SwapTotal")}


def limit_value(value: int) -> int | str:
    return "unlimited" if value == resource.RLIM_INFINITY else int(value)


def process_limits() -> dict[str, Any]:
    limits: dict[str, Any] = {}
    for name in ("RLIMIT_NPROC", "RLIMIT_STACK", "RLIMIT_AS", "RLIMIT_NOFILE", "RLIMIT_CORE"):
        if hasattr(resource, name):
            soft, hard = resource.getrlimit(getattr(resource, name))
            limits[name] = {"soft": limit_value(soft), "hard": limit_value(hard)}
    kernel = {}
    for name in ("threads-max", "pid_max"):
        path = Path("/proc/sys/kernel") / name
        kernel[name] = int(path.read_text().strip()) if path.is_file() else None
    return {"rlimits": limits, "kernel_limits": kernel, "cgroup_limits": cgroup_limits()}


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
        "sysconfig": {
            name: sysconfig.get_config_var(name)
            for name in ("CC", "CFLAGS", "LDFLAGS", "SOABI", "MULTIARCH")
        },
        "numpy": {"version": numpy.__version__, "build_configuration": numpy.show_config(mode="dicts")},
        "scipy": {"version": scipy.__version__, "build_configuration": scipy.show_config(mode="dicts")},
    }


def cmake_build_record(path: Path, compiler: dict[str, Any]) -> dict[str, Any]:
    cache_path = path.resolve() / "CMakeCache.txt"
    cache_bytes = cache_path.read_bytes()
    values = parse_key_values(cache_bytes.decode("utf-8", errors="replace"))
    relevant = (
        "CMAKE_BUILD_TYPE", "CMAKE_HOME_DIRECTORY", "CMAKE_CXX_COMPILER", "CMAKE_CXX_FLAGS",
        "CMAKE_CXX_FLAGS_RELEASE", "CMAKE_EXE_LINKER_FLAGS", "GISMO_OPTIONAL",
        "GISMO_OPTIONAL_HEAD", "GISMO_WITH_OPENMP", "GISMO_WITH_PARDISO",
    )
    return {
        "cache_path": str(cache_path),
        "cache_sha256": sha256(cache_bytes),
        "settings": {name: values.get(name) for name in relevant},
        "compiler": compiler,
    }


def pinned_gismo_link(binary: Path, install: Path) -> str:
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(install / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    linked = subprocess.check_output(
        ["ldd", str(binary.resolve(strict=True))], env=env, text=True, stderr=subprocess.STDOUT
    ).strip()
    matches = [line.strip() for line in linked.splitlines() if "libgismo.so.26" in line]
    if len(matches) != 1 or " => " not in matches[0]:
        raise ValueError(f"G+Smo surface utility has no unique dynamic link to pinned libgismo: {matches}")
    stable_link = matches[0].split(" (", 1)[0]
    resolved = Path(stable_link.split(" => ", 1)[1]).resolve(strict=True)
    expected = (install / "lib/libgismo.so.26").resolve(strict=True)
    if resolved != expected:
        raise ValueError(f"G+Smo surface utility resolved an unexpected libgismo: {resolved}")
    return stable_link


def input_hashes(root: Path) -> dict[str, Any]:
    fixed = (
        "Cargo.toml", "Cargo.lock", "docs/results/rust-gismo-fieldcraft-elasticity-protocol.md",
        "docs/results/fieldcraft-compact-current-oracle.json",
        "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json",
        "tests/references/gismo_elasticity/requirements-oracle.lock",
        "tests/references/gismo_elasticity/python-version.txt",
        "tests/references/gismo_elasticity/oracle_environment.json",
        "tests/references/gismo_elasticity/manifests/index.json",
        "tests/references/gismo_elasticity/gismo_mapper_audit.json",
        "tests/references/gismo_elasticity/boundary_load_audit.json",
        "tests/references/gismo_elasticity/prerun_recipe_rebuild.json",
        "scripts/benchmarking/gismo_fieldcraft/manifest.py",
        "scripts/benchmarking/gismo_fieldcraft/campaign_environment.py",
        "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
        "scripts/benchmarking/gismo_fieldcraft/audit_gismo_mapper.py",
        "scripts/benchmarking/gismo_fieldcraft/audit_boundary_loads.py",
        "tests/references/gismo_elasticity/oracle.py",
        "tests/references/gismo_elasticity/scipy_oracle.py",
    )
    files = {path: file_hash(root / path) for path in fixed}
    recipe_models = {}
    for case, (recipe, model, expected_recipe, expected_model) in verify_recipe_rebuild.CASES.items():
        recipe_hash, model_hash = file_hash(root / recipe), file_hash(root / model)
        if recipe_hash != expected_recipe or model_hash != expected_model:
            raise ValueError(f"frozen recipe/model input hash mismatch for {case}")
        recipe_models[case] = {"recipe_sha256": recipe_hash, "model_sha256": model_hash}
    manifest_index = json.loads((root / fixed[8]).read_bytes())
    manifest_files = {}
    for entry in manifest_index["entries"]:
        path = entry["path"]
        digest = file_hash(root / "tests/references/gismo_elasticity/manifests" / path)
        if digest != entry["manifest_sha256"]:
            raise ValueError(f"neutral manifest hash differs from frozen index: {path}")
        manifest_files[path] = digest
    if sha256((root / fixed[8]).read_bytes()) != MANIFEST_INDEX_SHA256:
        raise ValueError("frozen neutral manifest index SHA differs from protocol")
    return {"repository_files": files, "five_recipe_and_model_pairs": recipe_models, "fifteen_neutral_manifests": manifest_files}


def capture_rust_toolchain(root: Path) -> dict[str, Any]:
    rust_release = tomllib.loads((root / "Cargo.toml").read_text()).get("profile", {}).get("release", {})
    rustup = tool_record("rustup", ["--version"])
    paths = {name: Path(command_output([rustup["path"], "which", name])) for name in ("rustc", "cargo")}
    records = {}
    for name, version_arg in (("rustc", "-Vv"), ("cargo", "-V")):
        path = paths[name].resolve(strict=True)
        records[name] = {"path": str(path), "sha256": file_hash(path), "version": command_output([str(path), version_arg])}
    return {"rustup": rustup, "rustc": records["rustc"], "cargo": records["cargo"], "release_profile": rust_release}


def capture_cpp_toolchain(paths: dict[str, Path]) -> dict[str, Any]:
    gxx = tool_record("g++", ["--version"])
    cxx = tool_record("c++", ["--version"])
    cmake = tool_record("cmake", ["--version"])
    mapper_args = argparse.Namespace(
        binary=paths["mapper_binary"], gismo_source=paths["gismo_source"],
        gselasticity_source=paths["gsElasticity_source"], gismo_build=paths["gismo_build"],
        gismo_install=paths["gismo_install"],
    )
    pinned_build = audit_gismo_mapper.verify_pinned_build(mapper_args)
    main_cache = parse_key_values((paths["gismo_build"] / "CMakeCache.txt").read_text())
    mapper_cache = parse_key_values((paths["mapper_build"] / "CMakeCache.txt").read_text())
    compiler_details = {
        "gnu_gxx": gxx,
        "cmake_cxx_compiler": executable_record(Path(main_cache["CMAKE_CXX_COMPILER"])),
        "audit_utility_cxx_compiler": executable_record(Path(mapper_cache["CMAKE_CXX_COMPILER"])),
        "cxx_command": cxx,
        "cmake": cmake,
    }
    return {
        "gxx_version": command_output([gxx["path"], "-dumpfullversion", "-dumpversion"]),
        "cmake_version": cmake["version"].splitlines()[0],
        "compiler_details": compiler_details,
        "main_build": cmake_build_record(paths["gismo_build"], compiler_details["cmake_cxx_compiler"]),
        "mapper_build": cmake_build_record(paths["mapper_build"], compiler_details["audit_utility_cxx_compiler"]),
        "pinned_build": pinned_build,
    }


def capture_sources(root: Path, gismo: Path, gselasticity: Path) -> dict[str, Any]:
    production_clean = subprocess.run(
        ["git", "-C", str(root), "diff", "--quiet", INPUT_REVISION, "HEAD", "--", "src", "plugins", "Cargo.lock"],
        check=False,
    ).returncode == 0
    frozen_tree = {name: git_value(root, "rev-parse", f"{INPUT_REVISION}:{name}") for name in ("src", "plugins")}
    frozen_tree["Cargo.lock"] = git_value(root, "rev-parse", f"{INPUT_REVISION}:Cargo.lock")
    sources = {"gismo": git_source_record(gismo), "gsElasticity": git_source_record(gselasticity)}
    eigen = gismo / "external/gsEigen"
    if eigen.is_dir():
        sources["gsEigen_submodule"] = {
            "head": git_value(eigen, "rev-parse", "HEAD"),
            "tracked_worktree_clean": not bool(git_value(eigen, "status", "--porcelain", "--untracked-files=no")),
        }
    else:
        sources["gsEigen_submodule"] = {"present": False}
    return {"production_clean": production_clean, "frozen_tree": frozen_tree, "external_sources": sources}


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
    rust_h0_assembly = (
        executable_record(paths["rust_h0_assembly_binary"])
        if "rust_h0_assembly_binary" in paths
        else None
    )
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
        "mapper_executable": mapper,
        "surface_executable": surface,
    }
    if rust_h0_assembly is not None:
        result["rust_h0_assembly_executable"] = rust_h0_assembly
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
        "operating_system": {"distribution": os_release(), "kernel": platform.uname()._asdict(), "libc": platform.libc_ver(), "architecture": platform.machine()},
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


def expected_toolchain_pins(rust: dict[str, Any], cpp: dict[str, Any], python: dict[str, Any], executables: dict[str, Any], host: dict[str, Any]) -> dict[str, bool]:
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
    rust_flags_match = all(
        host["compiler_build_environment_variables"].get(name) is None
        for name in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_PROFILE_RELEASE_LTO", "CARGO_PROFILE_RELEASE_CODEGEN_UNITS")
    ) and not rust["release_profile"]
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
    }


def readiness_blockers(
    production_clean: bool,
    pins: dict[str, bool],
    gismo_campaign_binary: Path | None,
) -> list[str]:
    blockers = []
    if not production_clean:
        blockers.append("Rust production source or Cargo.lock differs from frozen revision")
    if not all(pins.values()):
        blockers.append("one or more compiler/runtime/build settings differ from protocol pins")
    if gismo_campaign_binary is None:
        blockers.append("no G+Smo campaign mechanics executable is pinned; available G+Smo binaries are audit-only")
    blockers.append("owner-approved h0 pilot sequence is not recorded")
    return blockers


def capture(args: argparse.Namespace) -> dict[str, Any]:
    root = args.root.resolve()
    paths = {
        "rust_binary": args.rust_binary.resolve(strict=True),
        "mapper_binary": args.mapper_binary.resolve(strict=True),
        "surface_binary": args.surface_binary.resolve(strict=True),
        "gismo_source": args.gismo_source.resolve(strict=True),
        "gsElasticity_source": args.gselasticity_source.resolve(strict=True),
        "gismo_build": args.gismo_build.resolve(strict=True),
        "mapper_build": args.mapper_build.resolve(strict=True),
        "gismo_install": args.gismo_install.resolve(strict=True),
    }
    rust_h0_assembly_binary = getattr(args, "rust_h0_assembly_binary", None)
    if rust_h0_assembly_binary is not None:
        paths["rust_h0_assembly_binary"] = rust_h0_assembly_binary.resolve(strict=True)
    rust = capture_rust_toolchain(root)
    cpp = capture_cpp_toolchain(paths)
    python = python_numeric_build()
    host = capture_host()
    sources = capture_sources(root, paths["gismo_source"], paths["gsElasticity_source"])
    inputs_exes = capture_inputs_and_executables(root, paths, cpp["pinned_build"])
    pins = expected_toolchain_pins(rust, cpp, python, inputs_exes, host)
    blockers = readiness_blockers(
        sources["production_clean"],
        pins,
        args.gismo_campaign_binary,
    )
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
            "gismo_install": str(paths["gismo_install"]),
        },
        **host,
        "toolchains": {
            "rustc": rust["rustc"], "cargo": rust["cargo"], "rustup": rust["rustup"],
            "rust_release_profile": rust["release_profile"],
            "rust_build_command": "cargo build --release --locked --offline --bin solidcraft-trivariate",
            "cxx_and_cmake": cpp["compiler_details"], "gismo_build": cpp["main_build"],
            "gismo_audit_utility_build": cpp["mapper_build"], "python_numeric_runtime": python,
            "expected_protocol_pins_match": pins,
        },
        "pinned_sources": {
            **sources["external_sources"],
            "rust_production_matches_frozen_revision": sources["production_clean"],
            "rust_frozen_git_tree_ids": sources["frozen_tree"],
        },
        "gismo_installed_artifacts": {
            "gismo_version": cpp["pinned_build"]["gismo_version"],
            "configuration": cpp["pinned_build"]["configuration"],
            "gismo_library": executable_record(library),
            "pkg_config": {"path": str(pkg_config.resolve()), "sha256": file_hash(pkg_config)},
            "gismo_cmake_cache_sha256": cpp["pinned_build"]["cmake_cache_sha256"],
            "surface_integral_utility_resolved_gismo_link": pinned_gismo_link(paths["surface_binary"], paths["gismo_install"]),
        },
        "campaign_executables": {
            "rust_cli": inputs_exes["rust_executable"],
            "gismo_campaign_mechanics_driver": executable_record(args.gismo_campaign_binary) if args.gismo_campaign_binary else None,
            "gismo_campaign_driver_status": "not provided; comparison solve remains blocked" if args.gismo_campaign_binary is None else "hash recorded; separate solver qualification required",
        },
        "read_only_audit_executables": {
            "native_gismo_mapper": inputs_exes["mapper_executable"],
            "native_gismo_surface_integral": inputs_exes["surface_executable"],
        },
        "input_hashes": inputs_exes["inputs"],
        "pre_run_evidence_sha256": {"mapper_audit": MAPPER_REPORT_SHA256, "support_load_audit": BOUNDARY_REPORT_SHA256, "independent_geometry_oracle": GEOMETRY_REPORT_SHA256},
        "process_local_protocol_wrapper": {
            "path": "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py",
            "sha256": file_hash(root / "scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py"),
            "thread_controls": THREAD_CONTROLS,
            "cpu_policy": "select one available CPU from the highest-capacity class in the frozen host record",
            "host_governor_changes": False,
        },
        "campaign_readiness": {
            "environment_capture_complete": True,
            "frozen_toolchain_pins_match": all(pins.values()),
            "ambient_affinity_matches_protocol": host["cpu_affinity"]["one_highest_capacity_logical_cpu_pinned"],
            "ambient_thread_variables_match_protocol": host["thread_environment"]["protocol_values_match"],
            "process_local_wrapper_policy_recorded": True,
            "process_local_wrapper_verified_by_no_solve_test": True,
            "gismo_campaign_driver_hash_recorded": args.gismo_campaign_binary is not None,
            "h0_pilot_authorized": False,
            "corpus_campaign_ready": False,
            "blockers": blockers,
            "note": "This snapshot records ambient host state. The wrapper applies runtime settings to child processes only and does not authorize or start a FieldCraft pilot.",
        },
        "fieldcraft_mechanics_assembled_or_solved": False,
    }
    if "rust_h0_assembly_executable" in inputs_exes:
        report["campaign_executables"]["rust_h0_assembly_driver"] = inputs_exes[
            "rust_h0_assembly_executable"
        ]
        report["campaign_readiness"]["rust_h0_assembly_driver_hash_recorded"] = True
    report["manifest_sha256"] = sha256(canonical_bytes(report))
    return report


def render(report: dict[str, Any]) -> bytes:
    return (json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + "\n").encode("ascii")


def verify_match(expected: dict[str, Any], current: dict[str, Any]) -> None:
    if render(expected) != render(current):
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
        command.add_argument("--rust-h0-assembly-binary", type=Path)
        command.add_argument("--mapper-binary", type=Path, required=True)
        command.add_argument("--surface-binary", type=Path, required=True)
        command.add_argument("--gismo-source", type=Path, required=True)
        command.add_argument("--gselasticity-source", type=Path, required=True)
        command.add_argument("--gismo-build", type=Path, required=True)
        command.add_argument("--mapper-build", type=Path, required=True)
        command.add_argument("--gismo-install", type=Path, required=True)
        command.add_argument("--gismo-campaign-binary", type=Path)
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
