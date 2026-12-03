#!/usr/bin/env python3
"""Run the embedded vertical-edge transaction sequence on installed SolidCraft."""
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

from check_solidcraft_edge_history import ROOT, active_feature, measure, operand_payload
from solidcraft_desktop_smoke import McpClient


def plate(bore=True):
    """The named 40×40×12 mm plate with an exact circular through bore."""
    return {
        "family": "sketch_layers_v2",
        "base_operation_id": "stock-op",
        "outer": {
            "id": "outline",
            "vertices": [[0, 0], [40, 0], [40, 40], [0, 40]],
            "entity_ids": [f"outer-{i}" for i in range(4)],
        },
        "operations": [{
            "id": "bore", "operation_id": "bore-op", "operation": "remove",
            "z_interval_mm": [0, 12],
            "nurbs_entities": [{
                "id": "bore-curve", "degree": 2,
                "knots": [0, 0, 0, 1, 1, 3, 3, 7, 7, 10, 10, 10],
                "controls": [[25, 20, 1], [25, 25, 1], [40, 50, 2],
                             [30, 50, 2], [60, 80, 4], [60, 60, 4],
                             [160, 120, 8], [200, 120, 8], [400, 320, 16]],
            }],
        }] if bore else [],
        "height_mm": 12,
    }


def current(client):
    return active_feature(client.execute("timeline.export_script", {}))


def parents(model):
    assert model["schema"] == "embedded_nurbs_operand_v1"
    assert model["body"]["schema"] == "native_nurbs_body_v1"
    volumes = model["body"]["parents"]
    return {parent["id"]: parent for parent in volumes}


def body_name(client):
    [body] = client.execute("model.body_features", {})["bodies"]
    return body["body"]


def select_edge(client, xy):
    body = body_name(client)
    edges = client.execute("model.edges", {"body": body})["edges"]
    hits = [
        edge for edge in edges
        if math.dist(edge["mid"][:2], xy) < 1e-5
        and abs(edge["end"][2] - edge["start"][2]) > 1e-5
    ]
    assert len(hits) == 1, (xy, [(e["index"], e["mid"]) for e in hits])
    edge = hits[0]
    return {"type": "edge", "body": body, "index": edge["index"], "point": edge["mid"]}


def check_top_edge_defaults(client, run, sharp_file):
    """Apply the ribbon's checked host tangent option to one native cap edge."""
    for entry, field, section_factor in (
        ("chamfer", "distance_mm", 0.5),
        ("fillet", "radius_mm", 1 - math.pi / 4),
    ):
        trial = sharp_file.with_name(f"cap-{entry}.sc")
        shutil.copyfile(sharp_file, trial)
        client.execute("doc.open", {"path": str(trial)})
        body = body_name(client)
        [edge] = [e for e in client.execute("model.edges", {"body": body})["edges"]
                  if e["mid"] == [40, 20, 12] and e["length"] == 40]
        pick = {"type": "edge", "body": body, "index": edge["index"], "point": edge["mid"]}
        amount = 0.25
        run(entry, {"selection": [pick], field: amount, "tangent_chain": True})
        expected_volume = 19200 - edge["length"] * section_factor * amount**2
        client.execute("file.save_as", {"path": str(trial)})
        client.execute("doc.open", {"path": str(trial)})
        assert math.isclose(measure(client), expected_volume, abs_tol=0.001), entry


def check_rectangular_cap_treatments(client, run, sharp_file):
    """Check the material left by mitred cap treatments after reopening."""
    setback = 2
    width, length, height = 40, 40, 12
    top = {(0, 20, 12), (40, 20, 12), (20, 0, 12), (20, 40, 12)}
    # At height x inside the bevel the rectangular cross section loses
    # 2*x from both dimensions. Integrating gives the four-edge loss.
    cases = (
        ("rim", "chamfer", [(top, setback)],
         (width + length) * setback**2 - 4 * setback**3 / 3),
        # For a round, inset(z) = r - sqrt(r² - z²) on [0,r].
        ("round", "fillet", [(top, setback)],
         2 * (width + length) * setback**2 * (1 - math.pi / 4)
         - 4 * setback**3 * (5 / 3 - math.pi / 2)),
        ("opposite", "chamfer", [({(0, 20, 12)}, 0.25), ({(40, 20, 12)}, setback)],
         length * (0.25**2 + setback**2) / 2),
    )
    for name, operation, edits, loss in cases:
        trial = sharp_file.with_name(f"cap-{name}.sc")
        shutil.copyfile(sharp_file, trial)
        client.execute("doc.open", {"path": str(trial)})
        for requested, size in edits:
            body = body_name(client)
            edges = client.execute("model.edges", {"body": body})["edges"]
            picks = [{"type": "edge", "body": body, "index": e["index"], "point": e["mid"]}
                     for e in edges if tuple(e["mid"]) in requested]
            assert len(picks) == len(requested), (name, picks)
            field = "radius_mm" if operation == "fillet" else "distance_mm"
            if name in {"round", "rim"}:
                before = current(client)
                try:
                    run(operation, {"selection": picks[:2], field: size})
                except RuntimeError as err:
                    assert "select" in str(err).lower(), str(err)
                else:
                    raise AssertionError("an incomplete perimeter was silently applied")
                assert current(client) == before
            run(operation, {"selection": picks, field: size, "tangent_chain": True})
        expected_volume = width * length * height - loss
        step = current(client)["step"]
        assert operand_payload(step)
        client.execute("file.save_as", {"path": str(trial)})
        client.execute("doc.open", {"path": str(trial)})
        assert current(client)["step"] == step
        volume = measure(client)
        assert math.isclose(volume, expected_volume, abs_tol=0.001), (name, volume, expected_volume)


    # Reuse the saved, treated operand; the far-side edit must survive a reopen
    # and keep the original upper round in both the geometry and its history.
    bottom = {(x, y, 0) for x, y, _ in top}
    first = sharp_file.with_name("cap-round.sc")
    client.execute("doc.open", {"path": str(first)})
    base = measure(client)
    original = json.loads(operand_payload(current(client)["step"]))["solidcraft_operand"]
    for entry, points, loss in [
        ("chamfer", bottom, (width + length) * 0.25**2 - 4 * 0.25**3 / 3),
        ("fillet", {(20, 0, 0)}, width * 0.25**2 * (1 - math.pi / 4)),
    ]:
        client.execute("doc.open", {"path": str(first)})
        body = body_name(client)
        picks = [{"type": "edge", "body": body, "index": e["index"], "point": e["mid"]}
                 for e in client.execute("model.edges", {"body": body})["edges"]
                 if tuple(e["mid"]) in points]
        assert len(picks) == len(points)
        field = "radius_mm" if entry == "fillet" else "distance_mm"
        run(entry, {"selection": picks, field: 0.25})
        step = current(client)["step"]
        history = json.loads(operand_payload(step))["solidcraft_operand"]
        assert history["operations"][:-1] == original["operations"]
        result = sharp_file.with_name(f"cap-round-then-{entry}.sc")
        client.execute("file.save_as", {"path": str(result)})
        client.execute("doc.open", {"path": str(result)})
        assert current(client)["step"] == step
        assert math.isclose(measure(client), base - loss, abs_tol=0.001), entry


def edit_state(client):
    commands = client.execute("timeline.export_script", {})["script"]["commands"]
    return commands, measure(client)


def check_undo_redo(client, before, after):
    assert before != after, "accepted edit produced no change"
    for action, expected in (("undo", before), ("redo", after)):
        client.execute("edit." + action, {})
        commands, volume = edit_state(client)
        assert commands == expected[0], f"{action} did not restore the feature history"
        assert math.isclose(volume, expected[1], rel_tol=1e-12, abs_tol=1e-8), (
            action, volume, expected[1]
        )


def run_workflow(client, run, out, bore):
    report = {
        "host": subprocess.check_output(["solidcraft-cli", "--version"], text=True).strip(),
        "selection": "live desktop model.edges index and midpoint; entry invoked by plugin.run",
        "steps": [],
    }

    def snapshot(label, expected_removed=None):
        feature = current(client)
        model = json.loads(operand_payload(feature["step"]))
        volume = measure(client)
        if expected_removed is not None:
            expected_volume = 12 * (40**2 - (math.pi * 25 if bore else 0)) - expected_removed
            assert math.isclose(volume, expected_volume, abs_tol=0.005), (
                label, volume, expected_volume
            )
        report["steps"].append({
            "label": label, "volume_mm3": volume,
            "step_sha256": hashlib.sha256(feature["step"].encode()).hexdigest(),
            "feature_name": feature["name"],
            "parent_count": len(parents(model)) if "body" in model else None,
            "operation_count": len(model.get("operations", [])) if "body" in model else 0,
        })
        (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        return feature, model, volume

    def edit(entry, xy, amount):
        field = "distance_mm" if entry == "chamfer" else "radius_mm"
        pick = select_edge(client, xy)
        return run(entry, {"selection": [pick], field: amount})

    run("build-recipe", {"recipe": "vertical-plate.recipe.json"})
    # The unprepared native source must be self-contained before the first pick.
    companion = out / "profile" / "companion" / "trivariate-model-1.json"
    if companion.exists():
        companion.rename(out / "original-companion.held-out.json")
    sharp, _, _ = snapshot("sharp through-bored plate" if bore else "sharp rectangular plate", 0)
    client.execute("file.save_as", {"path": str(out / "sharp.sc")})
    if not bore:
        check_top_edge_defaults(client, run, out / "sharp.sc")
        check_rectangular_cap_treatments(client, run, out / "sharp.sc")
        client.execute("doc.open", {"path": str(out / "sharp.sc")})
    first_reply = edit("chamfer", (0, 0), 0.5)
    first, first_model, _ = snapshot("first vertical chamfer", 1.5)
    assert first["id"] == sharp["id"] and len(first_model["operations"]) == 1, first_reply

    fillet_volume = lambda radius: 12 * (1 - math.pi / 4) * radius**2
    edit("fillet", (40, 0), 0.5)
    _, second_model, _ = snapshot("independent vertical fillet", 1.5 + fillet_volume(0.5))
    assert parents(first_model).keys() == parents(second_model).keys()
    second_edit = {key for key, value in parents(second_model).items()
                   if value != parents(first_model)[key]}
    assert second_edit

    edit("fillet", (0.5, 0), 0.75)
    replacement, replacement_model, replacement_volume = snapshot(
        "replace first chamfer from its current contact edge", fillet_volume(0.5) + fillet_volume(0.75)
    )
    assert len(replacement_model["operations"]) == 3
    assert parents(second_model).keys() == parents(replacement_model).keys()
    for key in second_edit:
        assert parents(replacement_model)[key] == parents(second_model)[key]
    first_key = first_model["operations"][0]["selection"]
    assert replacement_model["operations"][-1]["selection"] == first_key
    report["resolved_native_selection"] = first_key

    client.execute("file.save_as", {"path": str(out / "vertical-parent-demo.sc")})
    client.execute("doc.open", {"path": str(out / "vertical-parent-demo.sc")})
    reopened, reopened_model, _ = snapshot("save and reopen", fillet_volume(0.5) + fillet_volume(0.75))
    assert reopened == replacement and reopened_model == replacement_model

    try:
        edit("chamfer", (0.75, 0), 100)
    except RuntimeError as error:
        assert "SizeExceedsLocalLimit" in str(error), str(error)
        report["refusal"] = str(error)[-1000:]
    else:
        raise AssertionError("oversized replacement unexpectedly accepted")
    refused, refused_model, refused_volume = snapshot("oversized replacement refused atomically")
    assert refused == reopened and refused_model == reopened_model
    assert refused_volume == replacement_volume
    edit("chamfer", (0.75, 0), 0.375)
    _, continued, _ = snapshot("valid replacement after reopen", fillet_volume(0.5) + 6 * 0.375**2)
    assert parents(continued).keys() == parents(reopened_model).keys()
    assert continued["operations"][-1]["selection"] == first_key
    print(json.dumps(report, indent=2))



def check_perforated_plate(client, run, source, out):
    """Continue the saved 40 mm desktop plate after the top round and through-cut."""
    trial = out / "continued.sc"
    shutil.copyfile(source, trial)
    client.execute("doc.open", {"path": str(trial)})
    body = body_name(client)
    edges = client.execute("model.edges", {"body": body})["edges"]

    def bottom_outline(edge):
        points = [edge[key] for key in ("start", "mid", "end")]
        return all(abs(p[2]) < 1e-8 for p in points) and any(
            all(abs(p[axis] - side) < 1e-8 for p in points)
            for axis in (0, 1) for side in (0, 40)
        )

    def snapshot():
        commands = client.execute("timeline.export_script", {})["script"]["commands"]
        features = [row.get("params", {}).get("feature", {}) for row in commands]
        imports = [f for f in features if f.get("type") == "import"]
        history = json.loads(operand_payload(imports[-1]["step"]))["solidcraft_operand"]
        return commands, history["operations"]

    before, original = snapshot()
    volume = measure(client)
    assert len(original) == 2 and original[-1]["engine"] == "face_profile_extrusion_v1"
    picks = [{"type": "edge", "body": body, "index": e["index"], "point": e["mid"]}
             for e in edges if bottom_outline(e)]
    setback = 0.25
    run("chamfer", {"selection": picks, "distance_mm": setback})
    client.execute("file.save_as", {"path": str(trial)})
    client.execute("doc.open", {"path": str(trial)})
    after, operations = snapshot()
    assert len(after) == len(before) and after[:2] == before[:2]
    assert len(operations) == 3 and operations[:2] == original
    expected = volume - 80 * setback**2 + 4 * setback**3 / 3
    measured = measure(client)
    assert abs(measured - expected) < 1e-5, (measured, expected)
    print(f"Reopened {len(operations)} native operations, {measured:.9f} mm³")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--bore", action="store_true", help="use the through-bore stress case")
    parser.add_argument("--guest-ms", type=int, default=30000,
                        help="set the isolated GUI and CLI guest ceilings to this value")
    parser.add_argument("--continue-perforated-plate", type=Path,
                        help="saved native desktop plate with a top round and through-cut")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        parser.error(f"output directory must be empty: {out}")
    profile = out / "profile"
    prepare = [
        sys.executable, str(ROOT / "scripts/solidcraft_compact_desktop.py"),
        str(args.package.resolve(strict=True)), "--profile", str(profile), "--prepare-only",
    ]
    if args.guest_ms != 30000:
        if args.guest_ms <= 0:
            parser.error("--guest-ms must be positive")
        limits = out / "plugin-limits.json"
        limits.write_text(json.dumps({"max_deadline_ms": args.guest_ms}))
        prepare.extend(["--plugin-limits", str(limits)])
    subprocess.run(prepare, check=True, cwd=ROOT)
    (profile / "companion" / "vertical-plate.recipe.json").write_text(json.dumps(plate(args.bore)))
    env = {
        **os.environ, "XDG_DATA_HOME": str(profile / "data"),
        "SOLIDCRAFT_SETTINGS_DIR": str(profile / "settings"),
        "SOLIDCRAFT_CONTROL_DIR": str(profile / "control"),
        "SOLIDCRAFT_CONTROL_TOKEN": secrets.token_hex(32),
    }
    installed = profile / "data" / "solidcraft" / "plugins" / "solidcraft-trivariate"
    grants = json.loads(subprocess.check_output(
        ["solidcraft-cli", "--keep-plugin-approvals", "exec", "plugin.grants", "{}"], env=env
    ))["grants"]
    grant = next(g for g in grants if g["id"] == "solidcraft-trivariate" and g["status"] == "current")
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    with (out / "solidcraft.log").open("w") as log:
        app = subprocess.Popen(
            ["solidcraft", "--new-instance", "--control", str(port)],
            env=env, cwd=ROOT, stdout=log, stderr=log,
        )
        client = None
        try:
            until = time.monotonic() + 30
            while time.monotonic() < until and app.poll() is None:
                try:
                    client = McpClient(port, env, allow_path=out,
                                       response_timeout=max(40, args.guest_ms / 1000 + 15))
                    client.execute("document.inspect", {})
                    break
                except (OSError, RuntimeError, TimeoutError):
                    if client:
                        client.close()
                        client = None
                    time.sleep(0.3)
            if client is None:
                raise RuntimeError(f"desktop startup failed, see {out / 'solidcraft.log'}")

            def run(entry, params):
                before = edit_state(client) if entry in ("fillet", "chamfer", "extrude") else None
                reply = client.execute("plugin.run", {
                    "path": str(installed), "approval": grant["package_hash"],
                    "entry": entry, "params": params,
                })
                if reply.get("status") in {"error", "failed"}:
                    raise RuntimeError(reply)
                if before is not None:
                    check_undo_redo(client, before, edit_state(client))
                return reply

            if args.continue_perforated_plate:
                check_perforated_plate(client, run, args.continue_perforated_plate, out)
            else:
                run_workflow(client, run, out, args.bore)
        finally:
            if client:
                client.close()
            app.terminate()
            try:
                app.wait(timeout=10)
            except subprocess.TimeoutExpired:
                app.kill()
                app.wait(timeout=5)


if __name__ == "__main__":
    main()
