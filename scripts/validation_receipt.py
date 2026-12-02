#!/usr/bin/env python3
"""Run one validation command and reuse only exact successful receipts."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from validation_state import environment_state, git_common_dir, repo_root, source_state, toolchain_state


def write_json(path: Path, value: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent,
                                     prefix=f".{path.name}.", delete=False) as temporary:
        json.dump(value, temporary, indent=2, sort_keys=True)
        temporary.write("\n")
        temporary_path = Path(temporary.name)
    temporary_path.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--label", required=True, help="stable validation step name")
    parser.add_argument("--no-cache", action="store_true", help="always run the command")
    parser.add_argument("--replay-cached-log", action="store_true",
                        help="print a successful cached log on a cache hit")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("a command is required after --")
    make_flags = os.environ.get("MAKEFLAGS", "").split()
    if any((flag.startswith("-") and not flag.startswith("--") and "n" in flag[1:])
           or flag in {"--just-print", "--dry-run"} for flag in make_flags):
        print("refusing to record validation while make is in dry-run mode", file=sys.stderr)
        return 2

    root = repo_root()
    state = source_state(root)
    toolchain = toolchain_state()
    environment = environment_state()
    identity: dict[str, object] = {
        "label": args.label,
        "command": command,
        "source": {
            "git_tree": state["git_tree"],
            "source_tree_sha256": state["source_tree_sha256"],
            "tracked_diff_sha256": state["tracked_diff_sha256"],
            "untracked_sha256": state["untracked_sha256"],
            "cargo_lockfiles": state["cargo_lockfiles"],
            "cargo_config_sha256": state["cargo_config_sha256"],
        },
        "toolchain": toolchain,
        "environment": environment,
    }
    encoded = json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()
    key = hashlib.sha256(encoded).hexdigest()
    store = git_common_dir(root) / "validation-receipts"
    receipt_path = store / "success" / f"{key}.json"

    if not args.no_cache and receipt_path.is_file():
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        cached_log = Path(receipt["log"])
        if receipt.get("exit_code") == 0 and cached_log.is_file():
            print(f"[validation receipt hit] {args.label}: {key[:16]} "
                  f"({receipt['duration_seconds']:.2f}s on {receipt['recorded_at']})")
            print(f"log: {cached_log}")
            if args.replay_cached_log:
                sys.stdout.write(cached_log.read_text(encoding="utf-8", errors="replace"))
            return 0

    attempt = f"{time.time_ns()}-{os.getpid()}"
    log_path = store / "logs" / f"{key}-{attempt}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    started_at = datetime.now(timezone.utc).isoformat()
    start = time.monotonic()
    print(f"[validation run] {args.label}: {command}", flush=True)
    exit_code = 1
    with log_path.open("w", encoding="utf-8", errors="replace") as log:
        process: subprocess.Popen[str] | None = None
        try:
            process = subprocess.Popen(command, cwd=root, stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, text=True,
                                       encoding="utf-8", errors="replace", bufsize=1)
            assert process.stdout is not None
            for line in process.stdout:
                log.write(line)
                log.flush()
                sys.stdout.write(line)
                sys.stdout.flush()
            exit_code = process.wait()
        except KeyboardInterrupt:
            if process is not None and process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
            log.write("\nvalidation interrupted by user\n")
            exit_code = 130
        except OSError as error:
            message = f"unable to start command: {error}\n"
            log.write(message)
            sys.stderr.write(message)
            exit_code = 127
    duration = time.monotonic() - start
    record: dict[str, object] = {
        "fingerprint": key,
        "label": args.label,
        "command": command,
        "recorded_at": started_at,
        "duration_seconds": duration,
        "exit_code": exit_code,
        "source": state,
        "toolchain": toolchain,
        "environment": environment,
        "log_sha256": hashlib.sha256(log_path.read_bytes()).hexdigest(),
        "log": str(log_path),
    }
    if exit_code == 0:
        write_json(receipt_path, record)
        print(f"[validation receipt saved] {args.label}: {key[:16]} ({duration:.2f}s)")
    else:
        failure_path = store / "failures" / f"{attempt}-{key[:16]}.json"
        write_json(failure_path, record)
        print(f"[validation failure recorded] exit {exit_code}; log: {log_path}", file=sys.stderr)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
