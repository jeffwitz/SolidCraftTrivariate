"""Open a writable bracket session with its own kernel operand and plugin grants."""
import argparse
import os
from pathlib import Path
import shutil
import socket
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("package", type=Path)
    parser.add_argument("sessions", type=Path)
    parser.add_argument("inputs", type=Path, nargs="*", metavar="INPUT")
    args = parser.parse_intermixed_args()
    kit = Path(__file__).resolve().parents[1]
    fixtures = kit / "plugins/solidcraft-trivariate/tests"
    if len(args.inputs) == 2:
        document, model = args.inputs
    elif not args.inputs:
        document = fixtures / "ribbon-bracket-matched.sc"
        model = fixtures / "companion-bracket/trivariate-model-1.json"
    else:
        parser.error("supply both DESIGN.sc and MATCHING.model.json")
    for path in (document, model, args.package):
        if not path.is_file():
            parser.error(f"missing file {path}")
    args.sessions.mkdir(parents=True, exist_ok=True)
    session = Path(tempfile.mkdtemp(prefix="bracket-", dir=args.sessions.resolve()))
    profile = session / "profile"
    companion = profile / "companion"
    companion.mkdir(parents=True)
    working_document = session / document.name
    shutil.copyfile(document, working_document)
    shutil.copyfile(model, companion / "trivariate-model-1.json")
    port = os.environ.get("SOLIDCRAFT_CONTROL_PORT", "27880")
    if "SOLIDCRAFT_CONTROL_PORT" not in os.environ:
        with socket.socket() as probe:
            try:
                probe.bind(("127.0.0.1", int(port)))
            except OSError:
                probe.bind(("127.0.0.1", 0))
                port = str(probe.getsockname()[1])
    print(f"Working document: {working_document}", flush=True)
    print(f"SolidCraft control: 127.0.0.1:{port} ({profile / 'control'})", flush=True)
    command = [sys.executable, str(kit / "scripts/solidcraft_compact_desktop.py"),
               str(args.package.resolve()), str(working_document), "--profile", str(profile),
               "--control", port]
    if args.prepare_only:
        command.append("--prepare-only")
    os.execv(sys.executable, command)


if __name__ == "__main__":
    main()
