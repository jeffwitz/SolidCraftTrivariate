#!/usr/bin/env python3
"""Exercise native trivariate edge history in a disposable SolidCraft document."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import secrets
import shutil
import socket
import subprocess
import sys
import time

from solidcraft_desktop_smoke import McpClient


ROOT = Path(__file__).resolve().parents[1]
MARKER = "/* SOLIDCRAFT_TRIVARIATE_MODEL_V1_PART:"


def active_feature(export):
    rows = export.get("script", {}).get("commands", [])
    features = [step.get("params", {}).get("feature", {}) for step in rows]
    imports = [f for f in features if f.get("type") == "import" and not f.get("suppressed", False)]
    if len(imports) != 1:
        raise RuntimeError(f"expected one active imported body feature, found {len(imports)}")
    feature = imports[0]
    if not isinstance(feature.get("step"), str):
        raise RuntimeError("active imported feature has no STEP text")
    return feature


def operand_payload(step):
    parts = []
    cursor = 0
    while True:
        start = step.find(MARKER, cursor)
        if start < 0:
            break
        payload_start = start + len(MARKER)
        end = step.find(" */", payload_start)
        if end < 0:
            raise RuntimeError("truncated operand marker in STEP header")
        number, hex_data = step[payload_start:end].split(":", 1)
        index, total = (int(value) for value in number.split("/", 1))
        if total < 1 or not 1 <= index <= total or len(hex_data) > 512 or not hex_data:
            raise RuntimeError("invalid operand marker part")
        parts.append((index, total, hex_data))
        cursor = end + 3
    if not parts:
        return None
    parts.sort()
    total = parts[0][1]
    if len(parts) != total or any(index != position + 1 or count != total
                                  for position, (index, count, _) in enumerate(parts)):
        raise RuntimeError("missing, repeated or inconsistent operand marker part")
    if any(len(hex_data) != 512 for _, _, hex_data in parts[:-1]):
        raise RuntimeError("nonfinal operand marker part has the wrong chunk size")
    if sum(len(hex_data) for _, _, hex_data in parts) // 2 > 2 * 1024 * 1024:
        raise RuntimeError("embedded operand exceeds 2 MiB")
    return bytes.fromhex("".join(part[2] for part in parts)).decode("utf-8")


def measure(client):
    return client.execute("inspect.measure", {})["total"]["volume_mm3"]


def require_close(actual, expected, label):
    if abs(actual - expected) > max(1e-7, abs(expected) * 2e-12):
        raise RuntimeError(f"{label} volume changed: {actual} != {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path, help="candidate solidcraft-trivariate ZIP")
    parser.add_argument("out", type=Path, help="new disposable directory for profile and report")
    args = parser.parse_args()
    out = args.out.resolve()
    if out.exists() and any(out.iterdir()):
        parser.error(f"output directory must be empty: {out}")
    out.mkdir(parents=True, exist_ok=True)
    profile = out / "profile"
    document = out / "edge-history.sc"
    shutil.copy2(ROOT / "plugins/solidcraft-trivariate/tests/ribbon-bracket-matched.sc", document)
    package = args.package.resolve(strict=True)
    subprocess.run([sys.executable, str(ROOT / "scripts/solidcraft_compact_desktop.py"),
                    str(package), str(document), "--profile", str(profile),
                    "--prepare-only", "--external-consumer"], check=True, cwd=ROOT)
    companion = profile / "companion"
    companion.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ROOT / "plugins/solidcraft-trivariate/tests/companion-bracket/trivariate-model-1.json",
                 companion / "trivariate-model-1.json")
    env = {**os.environ, "XDG_DATA_HOME": str(profile / "data"),
           "SOLIDCRAFT_SETTINGS_DIR": str(profile / "settings")}
    installed = profile / "data/solidcraft/plugins/solidcraft-trivariate"
    grants = json.loads(subprocess.check_output(
        ["solidcraft-cli", "--keep-plugin-approvals", "exec", "plugin.grants", "{}"], env=env
    ))["grants"]
    grant = next(g for g in grants if g["id"] == "solidcraft-trivariate" and g["status"] == "current")

    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    control_dir = profile / "control"
    control_dir.mkdir(exist_ok=True)
    env.update({"SOLIDCRAFT_CONTROL_DIR": str(control_dir),
                "SOLIDCRAFT_CONTROL_TOKEN": secrets.token_hex(32)})
    log_path = out / "solidcraft.log"
    log = log_path.open("w")
    app = subprocess.Popen(["solidcraft", "--new-instance", "--control", str(port), str(document)],
                           env=env, cwd=ROOT, stdout=log, stderr=log)
    client = None
    report = {"host": "SolidCraft desktop", "document": str(document), "steps": []}

    def save_report():
        (out / "history-report.json").write_text(json.dumps(report, indent=2) + "\n")

    try:
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline and app.poll() is None:
            try:
                client = McpClient(port, env)
                client.execute("document.inspect", {})
                break
            except (OSError, RuntimeError, json.JSONDecodeError, TimeoutError):
                if client:
                    client.close()
                    client = None
                time.sleep(0.25)
        if client is None:
            raise RuntimeError(f"SolidCraft control did not start; see {log_path}")

        def export():
            return client.execute("timeline.export_script", {})

        def run(entry, params):
            return client.execute("plugin.run", {"path": str(installed), "approval": grant["package_hash"],
                                                  "entry": entry, "params": params})

        original_feature = active_feature(export())
        original_step = original_feature["step"]
        original_volume = measure(client)
        report["environment"] = {
            "solidcraft_cli": subprocess.check_output(["solidcraft-cli", "--version"], text=True).strip(),
            "plugin_zip_sha256": hashlib.sha256(package.read_bytes()).hexdigest(),
        }
        report["original"] = {"step_sha256": hashlib.sha256(original_step.encode()).hexdigest(),
                               "volume_mm3": original_volume}
        save_report()

        fixtures = ROOT / "plugins/solidcraft-trivariate/tests"
        outer_params = json.loads((fixtures / "ribbon-bracket-top-rails-live-chamfer.json").read_text())["params"]

        def lower_fillet(radius):
            edges = client.execute("model.edges", {"body": "SolidCraft boundary"})["edges"]
            near = [8.474764151900139, 11.707635891108245, 0.0]
            hits = [e for e in edges if math.dist(e["mid"], near) < 0.01]
            if len(hits) != 1:
                raise RuntimeError(f"expected one lower return at {near}, found {len(hits)}")
            edge = hits[0]
            return run("fillet", {"selection": [{"type": "edge", "body": "SolidCraft boundary",
                                                 "index": edge["index"], "point": edge["mid"]}],
                                  "radius_mm": radius, "tangent_chain": True})

        first_reply = run("chamfer", outer_params)
        first = active_feature(export())
        first_step = first["step"]
        first_payload = operand_payload(first_step)
        if not first_payload:
            (out / "first-export.json").write_text(json.dumps(export(), indent=2))
            raise RuntimeError(f"first edge edit did not persist its operand inside the native feature: {first_reply}")
        first_model = json.loads(first_payload)
        if len(first_model.get("solidcraft_operand", {}).get("operations", [])) != 1:
            raise RuntimeError("first operand history does not contain exactly one operation")
        first_volume = measure(client)
        if first_step == original_step or first_volume == original_volume:
            raise RuntimeError("first edit did not change the native feature")
        if abs(first_volume - 32141.34663386803) > 1e-5:
            raise RuntimeError(f"ten-rail chamfer volume differs from its host reference: {first_volume}")
        report["steps"].append({"operation": "10-rail chamfer", "volume_mm3": first_volume,
                                "removed_mm3": original_volume - first_volume,
                                "reference_removed_mm3": 3.432291666667})
        if not math.isclose(original_volume - first_volume, 3.432291666667,
                            rel_tol=0, abs_tol=2e-5):
            raise RuntimeError("outer chamfer removal differs from its independent analytic reference")
        save_report()

        client.execute("edit.undo", {})
        if active_feature(export())["step"] != original_step:
            raise RuntimeError("undo did not restore exact original STEP and operand")
        require_close(measure(client), original_volume, "undo first operation")
        client.execute("edit.redo", {})
        if active_feature(export())["step"] != first_step:
            raise RuntimeError("redo did not restore exact edited STEP and operand")
        require_close(measure(client), first_volume, "redo first operation")
        report["steps"].append({"undo_redo_single": "exact native STEP and geometry restored"})
        save_report()

        lower_fillet(0.25)
        second = active_feature(export())
        second_step = second["step"]
        second_model = json.loads(operand_payload(second_step) or "null")
        if len(second_model.get("solidcraft_operand", {}).get("operations", [])) != 2:
            raise RuntimeError("sequential native edge edit did not append its replay operation")
        second_volume = measure(client)
        report["steps"].append({"operation": "lower-return fillet", "volume_mm3": second_volume,
                                "removed_mm3": first_volume - second_volume,
                                "reference_removed_mm3": 1.227421834911})
        if not math.isclose(first_volume - second_volume, 1.227421834911,
                            rel_tol=0, abs_tol=2e-5):
            raise RuntimeError("lower return fillet removal differs from its independent analytic reference")
        save_report()

        client.execute("edit.undo", {})
        undone_once = active_feature(export())
        if undone_once["step"] != first_step:
            raise RuntimeError("one undo did not restore exact prior STEP and operand state")
        require_close(measure(client), first_volume, "undo to chamfer")
        report["steps"].append({"undo": "lower-return fillet", "exact_step_restore": True})

        client.execute("edit.undo", {})
        undone_twice = active_feature(export())
        if undone_twice["step"] != original_step:
            raise RuntimeError("second undo did not restore exact original STEP and operand")
        if operand_payload(undone_twice["step"]) is not None:
            raise RuntimeError("second undo left stale edited operand metadata")
        require_close(measure(client), original_volume, "undo to original")
        report["steps"].append({"undo": "10-rail chamfer", "exact_step_restore": True})

        client.execute("edit.redo", {})
        if active_feature(export())["step"] != first_step:
            raise RuntimeError("redo did not restore exact 10-rail chamfer STEP and operand")
        client.execute("edit.redo", {})
        if active_feature(export())["step"] != second_step:
            raise RuntimeError("second redo did not restore exact lower-return fillet STEP and operand")
        require_close(measure(client), second_volume, "redo final")
        report["steps"].append({"redo_twice": "exact STEP and operand restored"})

        client.execute("edit.undo", {})
        client.execute("edit.undo", {})
        if active_feature(export())["step"] != original_step:
            raise RuntimeError("branch setup failed to return to the exact original state")
        run("chamfer", {**outer_params, "distance_mm": 0.5})
        branched_step = active_feature(export())["step"]
        branch_model = json.loads(operand_payload(branched_step) or "null")
        if len(branch_model.get("solidcraft_operand", {}).get("operations", [])) != 1:
            raise RuntimeError("alternate edit after undo did not create a fresh one-operation branch")
        try:
            client.execute("edit.redo", {})
        except RuntimeError:
            pass
        else:
            raise RuntimeError("redo unexpectedly remained available after an alternate edit")
        before_refusal_volume = measure(client)
        try:
            lower_fillet(100)
        except RuntimeError as error:
            if "depth must fit strictly inside" not in str(error):
                raise
        else:
            raise RuntimeError("out-of-range edge edit was unexpectedly accepted")
        refused_state = active_feature(export())["step"]
        if refused_state != branched_step:
            raise RuntimeError("rejected edge edit changed the active STEP or operand")
        require_close(measure(client), before_refusal_volume, "rejected operation")
        report["steps"].append({"branch_after_undo": "accepted; redo cleared",
                                "rejected_edit": "exact prior STEP and volume preserved"})

        client.execute("file.save_as", {"path": str(out / "edited.sc")})
        client.execute("doc.open", {"path": str(out / "edited.sc")})
        reopened = active_feature(export())
        if reopened["step"] != branched_step or json.loads(operand_payload(reopened["step"])) != branch_model:
            raise RuntimeError("save/reopen did not preserve exact native geometry and operand history")
        require_close(measure(client), before_refusal_volume, "reopen")
        report["steps"].append({"reopen": "exact STEP and operand restored"})
        # Prove the reopened edited import is self-contained.
        (companion / "trivariate-model-1.json").rename(companion / "original-model.held-out.json")
        lower_fillet(0.25)
        continued = json.loads(operand_payload(active_feature(export())["step"]) or "null")
        if len(continued.get("solidcraft_operand", {}).get("operations", [])) != 2:
            raise RuntimeError("editing the reopened document did not extend its native history")
        if abs(before_refusal_volume - measure(client) - 1.227421834911) > 2e-5:
            raise RuntimeError("post-reopen edit disagrees with the analytic lower-return removal")
        report["steps"].append({"operation_after_reopen": "lower-return fillet on the edited document, source companion held out"})
        (out / "history-report.json").write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, indent=2))
    finally:
        if client:
            client.close()
        app.terminate()
        try:
            app.wait(timeout=10)
        except subprocess.TimeoutExpired:
            app.kill()
            app.wait(timeout=5)
        log.close()


if __name__ == "__main__":
    main()
