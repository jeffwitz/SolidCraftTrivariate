"""Replay a SolidCraft command history and export persistent face names."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def export(source, output, cli):
    history = json.loads(source.read_text())
    script = history.get("script", history)
    commands = script.get("commands") if isinstance(script, dict) else None
    if not isinstance(commands, list):
        raise ValueError("input must be a SolidCraft command history")
    output.parent.mkdir(parents=True, exist_ok=True)
    replay_data = {"commands": list(commands)}
    replay_data["commands"].append(
        {
            "command": "file.export_step",
            "params": {"path": str(output), "persistent_face_names": True},
        }
    )
    with tempfile.TemporaryDirectory(prefix="solidcraft-named-step-") as temp:
        replay_path = Path(temp) / "export.json"
        replay_path.write_text(json.dumps(replay_data))
        subprocess.run(
            [str(cli), "run", str(replay_path), "--quiet", "--param-check", "strict"],
            check=True,
            timeout=900,
        )
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"SolidCraft did not write {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("step", type=Path)
    parser.add_argument("--cli", type=Path, default=Path(shutil.which("solidcraft-cli") or ""))
    args = parser.parse_args()
    if not args.cli.is_file():
        raise FileNotFoundError(f"SolidCraft CLI not found: {args.cli}")
    version = subprocess.run(
        [str(args.cli), "--version"], check=True, capture_output=True, text=True
    ).stdout.strip()
    if version != "solidcraft-cli 0.63.0":
        raise RuntimeError(f"expected SolidCraft CLI 0.63.0, got {version}")
    export(args.history.resolve(), args.step.resolve(), args.cli.resolve())
    print(f"{args.step.resolve()} ({args.step.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
