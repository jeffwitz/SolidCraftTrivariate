#!/usr/bin/env python3
"""Audit the native features of a saved SolidCraft document (S3 sidecars).

For every final body: its source import must embed a `native_feature_ref_v1`
reference; the referenced revision must exist in the companion folder with
the referenced SHA-256 digest; the kernel CLI (`audit-native-feature`)
reads it (UUID, body digest and certificate context checked), rebuilds the
state from the definition (planner base and native edits) and compares it
with the stored body; the split-edge STEP of the stored body must equal the
displayed import's STEP DATA byte for byte.

Usage: check_native_feature_document.py DOCUMENT.sc --companion DIR --kernel CLI [--json OUT]
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from check_solidcraft_embedded_edges import operand_payload


def inventory(document):
    request = {"commands": [{"command": c, "params": {}} for c in ("model.body_features", "timeline.export_script")]}
    reply = subprocess.run(["solidcraft-cli", "run", "-", "--in", document, "--results"],
                           input=json.dumps(request), text=True, capture_output=True)
    if reply.returncode:
        raise SystemExit(reply.stderr)
    bodies, timeline = json.loads(reply.stdout)
    # SolidCraft omits the optional home camera from its command script.
    missing = [item for item in timeline.get("omitted", []) if item != "the Home view"]
    if missing:
        raise SystemExit(f"incomplete feature history: {missing}")
    features = {row["params"]["feature"]["id"]: row["params"]["feature"]
                for row in timeline["script"]["commands"] if row["command"] == "timeline.add"}
    return bodies["bodies"], features


def audit_body(body, features, companion, kernel):
    [source] = body["features"][-1:] if len(body["features"]) == 1 else [None]
    if source is None:
        raise AssertionError(f"{body['body']}: {len(body['features'])} contributing features")
    feature = features[source["id"]]
    if feature["type"] != "import" or feature.get("suppressed", False):
        raise AssertionError(f"{body['body']}: comes from {feature['type']}, expected a native import")
    payload = operand_payload(feature["step"])
    if not payload:
        raise AssertionError(f"{body['body']}: no embedded reference")
    reference = json.loads(payload)
    if reference.get("schema") != "native_feature_ref_v1":
        raise AssertionError(f"{body['body']}: embedded model {reference.get('schema')}, expected native_feature_ref_v1")
    digest = reference["revision"].removeprefix("sha256:")
    path = companion / f"native-{reference['uuid']}-{digest}.json"
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise AssertionError(f"{path.name}: digest differs from the reference")
    with tempfile.TemporaryDirectory() as work:
        step = Path(work) / "stored.step"
        reply = subprocess.run([kernel, "audit-native-feature", path, step], text=True, capture_output=True)
        if reply.returncode:
            raise AssertionError(f"{path.name}: kernel audit refused: {reply.stderr.strip() or reply.stdout.strip()}")
        audit = json.loads(reply.stdout)
        if audit["uuid"] != reference["uuid"]:
            raise AssertionError(f"{path.name}: UUID differs from the reference")
        if not audit["definition_reproduces_body"]:
            raise AssertionError(f"{path.name}: the definition does not reproduce the stored body")
        _, marker, displayed = feature["step"].partition("\nDATA;\n")
        _, stored_marker, stored = step.read_text().partition("\nDATA;\n")
        if not (marker and stored_marker and displayed == stored):
            raise AssertionError(f"{path.name}: stored body STEP differs from the displayed import")
    return {"body": body["body"], "feature": source["id"], "uuid": reference["uuid"],
            "revision": reference["revision"], "host_feature": reference["host_feature"],
            "edits": audit["edits"], "engines": audit["engines"], "operations": audit["operations"],
            "body_digest": audit["body_digest"],
            "context": audit["context"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("document", type=Path)
    parser.add_argument("--companion", required=True, type=Path)
    parser.add_argument("--kernel", required=True, type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    document = args.document.resolve(strict=True)
    bodies, features = inventory(document)
    if not bodies:
        raise SystemExit("no body")
    try:
        rows = [audit_body(b, features, args.companion.resolve(strict=True), args.kernel.resolve(strict=True))
                for b in bodies]
    except (AssertionError, KeyError, ValueError, OSError) as error:
        raise SystemExit(f"Native audit refused: {error}") from error
    report = {"document": document.name, "sha256": hashlib.sha256(document.read_bytes()).hexdigest(), "bodies": rows}
    if args.json:
        args.json.write_text(json.dumps(report, indent=1))
    print(f"{document.name}: {len(rows)} native bodies audited, sha256={report['sha256']}")
    for row in rows:
        print(f"  {row['body']}: uuid {row['uuid']} revision {row['revision'][:19]} edits {row['edits']} "
              f"engines {row['engines']} operations {row['operations']}")


if __name__ == "__main__":
    main()
