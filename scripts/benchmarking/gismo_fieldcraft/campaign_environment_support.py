"""Exact file, Git, CMake and runtime-library records for campaign capture."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def render(report: dict[str, Any]) -> bytes:
    return (json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + "\n").encode("ascii")


def file_hash(path: Path) -> str:
    if not path.is_file():
        raise FileNotFoundError(path)
    return sha256(path.read_bytes())


def file_record(path: Path) -> dict[str, Any]:
    resolved = path.resolve(strict=True)
    if not resolved.is_file():
        raise ValueError(f"required path is not a regular file: {resolved}")
    return {"path": str(resolved), "sha256": file_hash(resolved), "size_bytes": resolved.stat().st_size}


def command_output(argv: list[str]) -> str:
    return subprocess.check_output(argv, text=True, stderr=subprocess.STDOUT).strip()


def executable_record(path: Path) -> dict[str, Any]:
    resolved = path.resolve(strict=True)
    if not resolved.is_file() or not os.access(resolved, os.X_OK):
        raise ValueError(f"required executable is not an executable file: {resolved}")
    return file_record(resolved)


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


def git_source_record(
    path: Path,
    include_paths: tuple[str, ...] = (".",),
    exclude_paths: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Record tracked changes and content hashes for all visible untracked files."""
    head = git_value(path, "rev-parse", "HEAD")
    pathspec = [*include_paths, *(f":(exclude){item}" for item in exclude_paths)]
    status = subprocess.check_output(
        [
            "git",
            "-C",
            str(path),
            "status",
            "--porcelain=v1",
            "--untracked-files=all",
            "--ignore-submodules=none",
            "-z",
            "--",
            *pathspec,
        ]
    )
    diff = subprocess.check_output(
        [
            "git",
            "-C",
            str(path),
            "diff",
            "--binary",
            "HEAD",
            "--",
            *pathspec,
        ]
    )
    untracked = subprocess.check_output(
        [
            "git",
            "-C",
            str(path),
            "ls-files",
            "--others",
            "--exclude-standard",
            "-z",
            "--",
            *pathspec,
        ]
    )
    untracked_hashes: dict[str, str] = {}
    for raw_name in untracked.split(b"\0"):
        if not raw_name:
            continue
        name = raw_name.decode("utf-8", errors="surrogateescape")
        candidate = path / name
        if candidate.is_symlink():
            digest = sha256(os.readlink(candidate).encode("utf-8", errors="surrogateescape"))
        elif candidate.is_file():
            digest = file_hash(candidate)
        else:
            raise ValueError(f"untracked source entry is not a regular file or symlink: {candidate}")
        untracked_hashes[name] = digest
    return {
        "path": str(path.resolve()),
        "head": head,
        "source_worktree_clean": not bool(status),
        "tracked_worktree_clean": not bool(status),
        "status_sha256": sha256(status),
        "tracked_status_sha256": sha256(status),
        "tracked_diff_sha256": sha256(diff),
        "untracked_files": untracked_hashes,
        "untracked_files_sha256": sha256(canonical_bytes(untracked_hashes)),
        "excluded_paths": list(exclude_paths),
    }


def cmake_build_record(
    path: Path,
    compiler: dict[str, Any],
    *,
    expected_source: Path | None = None,
    target: str | None = None,
) -> dict[str, Any]:
    cache_path = path.resolve() / "CMakeCache.txt"
    cache_bytes = cache_path.read_bytes()
    values = parse_key_values(cache_bytes.decode("utf-8", errors="replace"))
    relevant = (
        "CMAKE_BUILD_TYPE",
        "CMAKE_HOME_DIRECTORY",
        "CMAKE_GENERATOR",
        "CMAKE_MAKE_PROGRAM",
        "CMAKE_CXX_COMPILER",
        "CMAKE_CXX_FLAGS",
        "CMAKE_CXX_FLAGS_RELEASE",
        "CMAKE_EXE_LINKER_FLAGS",
        "GISMO_OPTIONAL",
        "GISMO_OPTIONAL_HEAD",
        "GISMO_WITH_OPENMP",
        "GISMO_WITH_PARDISO",
        "GISMO_SOURCE_DIR",
        "GS_ELASTICITY_SOURCE_DIR",
        "CMAKE_EXPORT_COMPILE_COMMANDS",
    )
    home_directory = values.get("CMAKE_HOME_DIRECTORY")
    if expected_source is not None:
        expected = expected_source.resolve(strict=True)
        actual = Path(home_directory).resolve(strict=True) if home_directory else None
        if actual != expected:
            raise ValueError(f"CMake build source differs from expected source: {home_directory!r} != {expected}")
    metadata_files = {}
    candidates = ["build.ninja", "Makefile", "compile_commands.json"]
    if target is not None:
        candidates.append(f"CMakeFiles/{target}.dir/link.txt")
    for relative in candidates:
        candidate = path.resolve() / relative
        if candidate.is_file():
            metadata_files[relative] = file_hash(candidate)
    if target is not None and f"CMakeFiles/{target}.dir/link.txt" not in metadata_files:
        raise ValueError(f"CMake build metadata is missing the link command for target {target}")
    if not any(name in metadata_files for name in ("build.ninja", "Makefile")):
        raise ValueError(f"CMake build metadata has no recognized generator file: {path}")
    return {
        "cache_path": str(cache_path),
        "cache_sha256": sha256(cache_bytes),
        "settings": {name: values.get(name) for name in relevant},
        "source_directory": str(Path(home_directory).resolve()) if home_directory else None,
        "build_metadata_sha256": metadata_files,
        "target": target,
        "compiler": compiler,
    }


def pinned_gismo_link(binary: Path, install: Path) -> str:
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = str(install / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    linked = subprocess.check_output(
        ["ldd", str(binary.resolve(strict=True))],
        env=env,
        text=True,
        stderr=subprocess.STDOUT,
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


def effective_dynamic_libraries(binary: Path, install: Path) -> dict[str, Any]:
    resolved_binary = binary.resolve(strict=True)
    environment = os.environ.copy()
    environment["LD_LIBRARY_PATH"] = str(install.resolve(strict=True) / "lib") + os.pathsep + environment.get("LD_LIBRARY_PATH", "")
    output = subprocess.check_output(
        ["ldd", str(resolved_binary)],
        env=environment,
        text=True,
        stderr=subprocess.STDOUT,
    ).strip()
    if "not found" in output or "statically linked" in output:
        raise ValueError(f"G+Smo campaign driver has unresolved or non-dynamic dependencies: {output}")
    records: dict[str, dict[str, Any]] = {}
    for line in output.splitlines():
        match = re.match(r"^\s*(\S+)\s+=>\s+(\S+)\s+\(0x[0-9a-fA-F]+\)\s*$", line)
        direct = re.match(r"^\s*(/\S+)\s+\(0x[0-9a-fA-F]+\)\s*$", line)
        if match:
            name, raw_path = match.groups()
        elif direct:
            raw_path = direct.group(1)
            name = Path(raw_path).name
        else:
            continue
        library_path = Path(raw_path).resolve(strict=True)
        records[name] = {
            "path": str(library_path),
            "sha256": file_hash(library_path),
            "size_bytes": library_path.stat().st_size,
        }
    gismo = records.get("libgismo.so.26")
    expected_gismo = (install.resolve(strict=True) / "lib/libgismo.so.26.9.0").resolve(strict=True)
    if gismo is None or Path(gismo["path"]) != expected_gismo:
        raise ValueError("G+Smo campaign driver does not resolve the pinned G+Smo library")
    if not records:
        raise ValueError("could not resolve dynamic library identities for G+Smo campaign driver")
    return {"libraries": records, "pinned_gismo_library_match": True}


def frozen_production_state(root: Path, frozen_revision: str) -> dict[str, Any]:
    paths = ("src", "plugins", "Cargo.lock")
    pathspec = ["--", *paths]
    diff = subprocess.check_output(
        [
            "git",
            "-C",
            str(root),
            "diff",
            "--binary",
            frozen_revision,
            *pathspec,
        ]
    )
    status = subprocess.check_output(
        [
            "git",
            "-C",
            str(root),
            "status",
            "--porcelain=v1",
            "--untracked-files=all",
            "-z",
            "--ignore-submodules=none",
            *pathspec,
        ]
    )
    untracked = subprocess.check_output(
        [
            "git",
            "-C",
            str(root),
            "ls-files",
            "--others",
            "--exclude-standard",
            "-z",
            *pathspec,
        ]
    )
    untracked_hashes = {}
    for raw_name in untracked.split(b"\0"):
        if not raw_name:
            continue
        name = raw_name.decode("utf-8", errors="surrogateescape")
        candidate = root / name
        if candidate.is_symlink():
            digest = sha256(os.readlink(candidate).encode("utf-8", errors="surrogateescape"))
        elif candidate.is_file():
            digest = file_hash(candidate)
        else:
            raise ValueError(f"untracked production entry is not a regular file or symlink: {candidate}")
        untracked_hashes[name] = digest
    return {
        "frozen_revision": frozen_revision,
        "worktree_clean_against_frozen_revision": not diff and not status,
        "diff_sha256": sha256(diff),
        "status_sha256": sha256(status),
        "untracked_files": untracked_hashes,
        "untracked_files_sha256": sha256(canonical_bytes(untracked_hashes)),
    }
