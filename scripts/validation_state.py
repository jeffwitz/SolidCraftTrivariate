#!/usr/bin/env python3
"""Stable source/configuration fingerprints shared by validation tools."""

from __future__ import annotations

import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys


ENVIRONMENT_KEYS = (
    "CARGO_BUILD_JOBS",
    "CARGO_BUILD_TARGET",
    "CARGO_HOME",
    "CARGO_INCREMENTAL",
    "CARGO_NET_OFFLINE",
    "CARGO_PROFILE_CHECKED_DEBUG_ASSERTIONS",
    "CARGO_PROFILE_CHECKED_OPT_LEVEL",
    "CARGO_PROFILE_CHECKED_OVERFLOW_CHECKS",
    "CARGO_PROFILE_DEV_OPT_LEVEL",
    "CARGO_PROFILE_RELEASE_OPT_LEVEL",
    "CARGO_PROFILE_TEST_OPT_LEVEL",
    "CARGO_REGISTRIES_CRATES_IO_PROTOCOL",
    "CARGO_TARGET_DIR",
    "CARGO_ENCODED_RUSTFLAGS",
    "CHECK_PLUGIN",
    "EDGE_GENERALITY_BASE",
    "HOME",
    "MAKEFLAGS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "PATH",
    "PYTHONHASHSEED",
    "RUSTFLAGS",
    "RUSTDOCFLAGS",
    "RUSTUP_HOME",
    "RUSTUP_TOOLCHAIN",
)


def run(command: list[str], cwd: Path, check: bool = True) -> bytes:
    result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, check=False)
    if check and result.returncode:
        detail = result.stderr.decode(errors="replace").strip()
        raise RuntimeError(f"{' '.join(command)} failed: {detail}")
    return result.stdout


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def file_hash(path: Path) -> str | None:
    try:
        digest = hashlib.sha256()
        with path.open("rb") as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()
    except (OSError, IsADirectoryError):
        return None


def repo_root(start: Path | None = None) -> Path:
    base = start or Path.cwd()
    return Path(run(["git", "rev-parse", "--show-toplevel"], base).decode().strip())


def git_common_dir(root: Path) -> Path:
    path = run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"], root)
    return Path(path.decode().strip())


def _untracked_digest(root: Path) -> tuple[str, list[str]]:
    raw = run(["git", "ls-files", "--others", "--exclude-standard", "-z"], root)
    names = [name for name in raw.split(b"\0") if name]
    digest = hashlib.sha256()
    paths: list[str] = []
    for raw_name in sorted(names):
        path = root / os.fsdecode(raw_name)
        paths.append(os.fsdecode(raw_name))
        digest.update(len(raw_name).to_bytes(8, "big"))
        digest.update(raw_name)
        try:
            if path.is_symlink():
                digest.update(b"symlink\0")
                digest.update(os.fsencode(os.readlink(path)))
            else:
                digest.update(b"file\0")
                with path.open("rb") as source:
                    for chunk in iter(lambda: source.read(1024 * 1024), b""):
                        digest.update(chunk)
        except OSError as error:
            digest.update(f"unreadable:{type(error).__name__}:{error}".encode())
    return digest.hexdigest(), paths


def _cargo_configs(root: Path) -> dict[str, str | None]:
    candidates: set[Path] = set()
    current = root
    while True:
        for name in ("config", "config.toml"):
            candidates.add(current / ".cargo" / name)
        if current.parent == current:
            break
        current = current.parent
    cargo_home = Path(os.environ.get("CARGO_HOME", Path.home() / ".cargo"))
    for name in ("config", "config.toml"):
        candidates.add(cargo_home / name)
    result: dict[str, str | None] = {}
    for path in sorted(candidates, key=str):
        if not path.is_file():
            continue
        try:
            label = str(path.relative_to(root))
        except ValueError:
            try:
                label = f"cargo-home/{path.relative_to(cargo_home)}"
            except ValueError:
                label = str(path)
        result[label] = file_hash(path)
    return result


def _cargo_lockfiles(root: Path) -> dict[str, str | None]:
    tracked = run(["git", "ls-files", "-co", "--exclude-standard", "-z"], root)
    names = sorted({name for name in tracked.split(b"\0") if name
                    and os.path.basename(name) == b"Cargo.lock"})
    return {
        os.fsdecode(name): file_hash(root / os.fsdecode(name))
        for name in names
    }


def _python_packages() -> dict[str, object]:
    packages = sorted(
        (distribution.metadata.get("Name", "unknown"), distribution.version)
        for distribution in metadata.distributions()
    )
    encoded = json.dumps(packages, separators=(",", ":")).encode()
    return {"sha256": sha256(encoded), "count": len(packages)}


def source_state(start: Path | None = None) -> dict[str, object]:
    root = repo_root(start)
    head = run(["git", "rev-parse", "HEAD"], root).decode().strip()
    tree = run(["git", "rev-parse", "HEAD^{tree}"], root).decode().strip()
    status = run(["git", "status", "--porcelain=v1", "-z", "--untracked-files=all"], root)
    diff_hash = sha256(run(["git", "diff", "--binary", "HEAD", "--"], root)) if status else sha256(b"")
    untracked_hash, untracked_paths = _untracked_digest(root)
    source_key = json.dumps(
        {"tree": tree, "diff": diff_hash, "untracked": untracked_hash},
        sort_keys=True, separators=(",", ":")
    ).encode()
    return {
        "repository": str(root),
        "head_commit": head,
        "git_tree": tree,
        "dirty": bool(status),
        "source_tree_sha256": sha256(source_key),
        "tracked_diff_sha256": diff_hash,
        "untracked_sha256": untracked_hash,
        "untracked_paths": untracked_paths,
        "cargo_lockfiles": _cargo_lockfiles(root),
        "cargo_config_sha256": _cargo_configs(root),
    }


def toolchain_state() -> dict[str, str]:
    versions: dict[str, str] = {
        "python": sys.version.splitlines()[0],
        "python_packages": json.dumps(_python_packages(), sort_keys=True),
        "platform": platform.platform(),
        "cpu_count": str(os.cpu_count()),
    }
    for name, command in (("git", ["git", "--version"]),
                          ("cargo", [os.environ.get("CARGO", "cargo"), "--version"]),
                          ("rustc", [os.environ.get("RUSTC", "rustc"), "-Vv"])):
        try:
            versions[name] = subprocess.run(command, check=True, text=True,
                                            stdout=subprocess.PIPE,
                                            stderr=subprocess.STDOUT).stdout.strip()
        except (OSError, subprocess.CalledProcessError) as error:
            versions[name] = f"unavailable: {error}"
    return versions


def environment_state() -> dict[str, str | None]:
    return {key: os.environ.get(key) for key in ENVIRONMENT_KEYS}
