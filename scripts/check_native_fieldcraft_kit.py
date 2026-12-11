"""Reopen the completed packaged study in a real FieldCraft desktop on the CI display."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import select
import signal
import socket
import subprocess
import time

from check_fieldcraft_window import call


def check(kit, profile, binaries, output):
    companion = profile / "companion"
    receipt = json.loads((profile / "simulation-results/latest.json").read_bytes())
    original = Path(receipt["folder"]) / "solution/result.json"
    before = (original.stat().st_mtime_ns, hashlib.sha256(original.read_bytes()).digest())
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    output.mkdir(parents=True, exist_ok=True)
    wrapper = output / "fieldcraft-controlled"
    pidfile = output / "viewer.pid"
    # Add only the test control socket. FieldCraft receives the companion's archive argument.
    wrapper.write_text("#!/bin/sh\necho $$ > " + shlex.quote(str(pidfile)) + "\nexec "
                       + shlex.quote(str(binaries / "fieldcraft")) + f' --control {port} "$@"\n')
    wrapper.chmod(0o755)
    request = {key: receipt[key] for key in ("study_id", "uuid", "revision")}
    (companion / "simulation-open.json").write_text(json.dumps(request))
    try:
        subprocess.run([kit / "Lancer-SolidCraft.sh", "--new-document", "--profile", profile,
                        "--fieldcraft", wrapper, "--fieldcraft-cli", binaries / "fieldcraft-cli",
                        "--process-once"], cwd=output, check=True)
        status = json.loads((companion / "simulation-status.json").read_bytes())
        if not Path(status.get("fieldcraft_archive", "")).is_file():
            raise ValueError(f"Native results did not open: {status}")
        for _ in range(120):
            try:
                view = call(port, "engine.execute", {"command": "results.external.view", "params": {}})
                if view.get("cells") and view.get("view", {}).get("field") == "von_mises_mpa":
                    break
            except (ConnectionError, TimeoutError, RuntimeError):
                pass
            time.sleep(.5)
        else:
            raise TimeoutError("FieldCraft did not open the computed cell data")
        (output / "view.json").write_text(json.dumps(view))
        call(port, "ui.capture", {"path": str(output / "window.png"), "width": 1100, "height": 750})
        if before != (original.stat().st_mtime_ns, hashlib.sha256(original.read_bytes()).digest()):
            raise ValueError("Opening the post-processor rewrote the solution")
    finally:
        if pidfile.exists():
            try:
                pid = int(pidfile.read_text())
                fd = os.pidfd_open(pid)
                try:
                    os.kill(pid, signal.SIGTERM)
                    if not select.select([fd], [], [], 5)[0]:
                        os.kill(pid, signal.SIGKILL)
                        select.select([fd], [], [], 5)
                finally:
                    os.close(fd)
            except ProcessLookupError:
                pass


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("kit", "profile", "binaries", "output"):
        parser.add_argument(name, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    check(args.kit, args.profile, args.binaries, args.output)
