"""Fail closed on SolidCraft command grants and unguarded host call sites."""

import json
from pathlib import Path
import re

PLUGIN = Path(__file__).resolve().parents[1] / "plugins/solidcraft-trivariate"
COMMANDS = frozenset("""
    plugin.preview view.fit parameters.add parameters.list timeline.export_script timeline.add browser.visibility
    view.visual_style select.clear timeline.edit timeline.suppress model.body_features
    solid.fillet solid.chamfer solid.extrude solid.revolve
    model.faces solid.remove inspect.measure model.edges inspect.classify_points
""".split())


def check_manifest(manifest):
    runtime = manifest["runtime"]
    if set(runtime["commands"]) != COMMANDS:
        raise ValueError(f"Unreviewed host command grants: {set(runtime['commands']) ^ COMMANDS}")
    if runtime["permissions"]["command_groups"] != ["file"]:
        raise ValueError("Unreviewed command group permissions")


def check_sources():
    # Keep the generated WIT command binding behind a single policy boundary.
    for source in (PLUGIN / "src").rglob("*.rs"):
        text = source.read_text()
        if source.name == "commands.rs":
            if text.count("crate::craft::plugin::commands::run(name, args)") != 1:
                raise ValueError("Unexpected raw host command entry point")
            continue
        if re.search(r"craft\s*::\s*plugin\s*::\s*(commands|\*|\{[^}]*\bcommands\b)", text):
            raise ValueError(f"Raw host command interface in {source}")


if __name__ == "__main__":
    check_manifest(json.loads((PLUGIN / "plugin.json").read_text()))
    check_sources()
