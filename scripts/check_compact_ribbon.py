"""Verify the buttons actually drawn in the stock SolidCraft window under Xvfb."""
import argparse
import json
import os
from pathlib import Path
import secrets
import shutil
import math
import socket
import subprocess
import time

from solidcraft_desktop_smoke import screenshot


def control(port, token, method, params=None):
    request = {"id": 1, "method": method, "params": params or {}, "token": token}
    with socket.create_connection(("127.0.0.1", port), timeout=30) as client:
        client.sendall((json.dumps(request) + "\n").encode())
        reply = json.loads(client.makefile("rb").readline())
    if not reply.get("ok"):
        raise RuntimeError(f"{method}: {reply.get('error')}")
    return reply["result"]


def click_handle(port, token, name):
    for _ in range(40):
        rows = control(port, token, "ui.handles", {"prefix": name})
        hit = next((r for r in rows if r["name"] == name), None)
        if hit:
            control(port, token, "ui.click", {"x": hit["x"], "y": hit["y"]})
            return
        time.sleep(0.15)
    raise RuntimeError(f"unavailable desktop control: {name}")


def execute(port, token, command, params=None):
    return control(port, token, "engine.execute", {"command": command, "params": params or {}})


def open_stock(port, token, fixture):
    execute(port, token, "doc.open", {"path": str(fixture)})
    time.sleep(0.75)


def wait_volume(port, token, expected, label):
    for _ in range(120):
        measure = execute(port, token, "inspect.measure")
        if abs(measure["total"]["volume_mm3"] - expected) < 1e-5:
            return measure
        time.sleep(0.25)
    raise RuntimeError(f"{label} volume did not reach its reference: {measure['total']}")


def save_and_reopen(port, token, out, label, expected, env):
    document = out / f"clicked-{label}.sc"
    execute(port, token, "file.save_as", {"path": str(document)})
    reopened = json.loads(subprocess.check_output(["solidcraft-cli", "eval", str(document)],
                                                   env=env))
    if reopened["body_count"] != 1 or abs(reopened["total"]["volume_mm3"] - expected) > 1e-5:
        raise RuntimeError(f"saved {label} differs from its qualified reference: {reopened}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    token = secrets.token_hex(32)
    env = dict(os.environ, XDG_DATA_HOME=str(out / "data"), SOLIDCRAFT_SETTINGS_DIR=str(out / "settings"),
               SOLIDCRAFT_CONTROL_DIR=str(out / "control"), SOLIDCRAFT_CONTROL_TOKEN=token)
    subprocess.run(["python3", "scripts/solidcraft_compact_desktop.py", str(args.package.resolve()),
                    "--profile", str(out), "--prepare-only"], check=True)
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        port = listener.getsockname()[1]
    with (out / "desktop.log").open("w") as log:
        source_cases = Path("plugins/solidcraft-trivariate/tests").resolve()
        cases = out / "inputs"
        cases.mkdir(exist_ok=True)
        for name in ("dimensions-base.sc", "sketch-only.sc", "solid-shoulder.sc"):
            shutil.copyfile(source_cases / name, cases / name)
        fixture = cases / "dimensions-base.sc"
        shutil.copytree(source_cases / "companion-dimensions", out / "companion", dirs_exist_ok=True)
        app = subprocess.Popen(["solidcraft", "--new-instance", "--control", str(port),
                                str(fixture)], env=env, stdout=log, stderr=log)
        try:
            expected = {"solidcraft-trivariate." + name for name in
                        ("extrude", "revolve", "fillet", "chamfer", "publish-dimensions", "refresh-dimensions", "design-tree")}
            names = set()
            for _ in range(90):
                if app.poll() is not None:
                    raise RuntimeError("SolidCraft exited before exposing its ribbon")
                try:
                    names = {row["name"] for row in control(port, token, "ui.handles")}
                except (OSError, ValueError, RuntimeError):
                    pass
                visible = {s.removeprefix("button:") for s in names if s.startswith("button:")}
                if expected <= visible:
                    break
                time.sleep(0.5)
            windows = subprocess.check_output(["xdotool","search","--onlyvisible","--name","SolidCraft"],text=True).split()
            screenshot(windows[-1], out / "ribbon.png")
            (out / "handles.json").write_text(json.dumps(sorted(names),indent=2))
            print("Visible commands:", sorted(visible), flush=True)
            if not expected <= visible or "tab:SKETCH" not in names:
                raise RuntimeError("missing compact ribbon buttons: " + str(sorted(expected-visible)))
            unwanted = {v for v in visible if not v.startswith("sketch.") and v not in expected and v != "parameters.change"}
            tabs = names & {"tab:"+s for s in "MODEL SURFACE ASSEMBLE INSERT MANAGE VIEW INSPECT WELDMENTS".split()+["SHEET METAL"]}
            if unwanted or tabs:
                raise RuntimeError(f"unexpected ribbon commands or tabs: {unwanted}, {tabs}")
            # Start each action from an unmodified native document.
            for action, source, volume in [
                ("fillet", fixture, 384 - 12 * 0.25**2 * (1 - math.pi / 4)),
                ("chamfer", fixture, 384 - 12 * 0.25**2 / 2),
                ("extrude", cases / "sketch-only.sc", 184 * 12),
                ("revolve", cases / "solid-shoulder.sc", math.pi * (60**2 * 8 + 8**2 * 42)),
            ]:
                if action != "fillet":
                    open_stock(port, token, source)
                if action in ("fillet", "chamfer"):
                    execute(port, token, "select.set", {"items": [{
                        "type": "edge", "body": "SolidCraft boundary",
                        "index": 1, "point": [0, 0, 6],
                    }]})
                button = "button:solidcraft-trivariate." + action
                before = execute(port, token, "inspect.measure")["total"]
                files = {f: f.read_bytes() for f in (out / "companion").rglob("*") if f.is_file()}
                click_handle(port, token, button)
                time.sleep(5 if action == "revolve" else 2)
                screenshot(windows[-1], out / f"{action}-dialog.png")
                # Cancel the scratch design. Neither the host solid nor the
                # native sidecars may be changed by opening the form.
                click_handle(port, token, "plugin_dialog:cancel")
                for _ in range(40):
                    time.sleep(0.15)
                    if not any(h["name"] == "plugin_dialog:run" for h in control(port, token, "ui.handles")):
                        break
                else:
                    screenshot(windows[-1], out / f"{action}-cancel-failed.png")
                    raise RuntimeError(f"{action} dialog did not cancel")
                if before != execute(port, token, "inspect.measure")["total"]:
                    raise RuntimeError(f"{action} preview changed the design")
                if files != {f: f.read_bytes() for f in (out / "companion").rglob("*") if f.is_file()}:
                    raise RuntimeError(f"{action} preview wrote companion files")
                if action in ("fillet", "chamfer"):
                    execute(port, token, "select.set", {"items": [{
                        "type": "edge", "body": "SolidCraft boundary",
                        "index": 1, "point": [0, 0, 6],
                    }]})
                click_handle(port, token, button)
                # Wait until preview has settled and click inside the actual
                # window using the current layout, including any panel offset.
                time.sleep(1)
                run, = [h for h in control(port, token, "ui.handles")
                        if h["name"] == "plugin_dialog:run"]
                subprocess.run(["xdotool", "mousemove", "--window", windows[-1],
                                str(round(run["x"])), str(round(run["y"])),
                                "click", "1"], check=True)
                wait_volume(port, token, volume, action)
                save_and_reopen(port, token, out, action, volume, env)
                screenshot(windows[-1], out / f"{action}-result.png")
        finally:
            app.terminate()
            app.wait(timeout=10)


if __name__ == "__main__":
    main()
