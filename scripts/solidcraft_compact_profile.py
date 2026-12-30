"""Seed an isolated SolidCraft desktop profile with the trivariate sketch ribbon."""
import argparse
import json
import re
from pathlib import Path


def seed(folder, guest_ceiling_ms=None, max_fuel=None, update_ribbon=False, show_model=False):
    hidden = ["MODEL", "SURFACE", "ASSEMBLE", "INSERT", "INSPECT", "MANAGE",
              "VIEW", "SHEET METAL", "WELDMENTS"]
    if show_model:
        hidden.remove("MODEL")
    buttons = {"CREATE": ["sketch.create", "sketch.line", "sketch.rectangle.two_point",
                          "sketch.circle.center", "sketch.spline.fit_point", "sketch.spline.control_point"],
               "MODIFY": ["parameters.change"], "PATTERN": [], "REFERENCE": [], "INSPECT": [], "CONFIGURE": [],
               "CONSTRAIN": ["sketch.constraint.coincident", "sketch.constraint.horizontal_vertical"],
               "FINISH SKETCH": ["sketch.finish", "sketch.cancel"]}
    profile = {"preferences": {"hidden_toolbar_tabs": hidden, "sketch_tab_always": True,
                               "ribbon_tabs_only": False, "ribbon_labels": True},
               "toolbar": {"version": 4, "panels": {"DESIGN/SKETCH/" + k: v for k, v in buttons.items()}}}
    if guest_ceiling_ms is not None:
        profile["preferences"]["plugin_max_deadline_ms"] = guest_ceiling_ms
    if max_fuel is not None:
        profile["preferences"]["plugin_max_fuel"] = max_fuel
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "app.ron"
    # eframe stores a map of string keys to string values in RON.
    # This map uses only ASCII JSON strings, which are also valid RON strings.
    if not target.exists():
        with target.open("x") as stream:
            json.dump({"solidcraft.prefs": json.dumps(profile)}, stream)
    elif update_ribbon or guest_ceiling_ms is not None or max_fuel is not None:
        # Update only our layout in the dedicated profile. Preserve grants,
        # project paths, other eframe settings and the open document.
        original = target.read_text()
        match = re.search(r'("solidcraft\.prefs":\s*)("(?:\\.|[^"\\])*")', original)
        if match is None:
            raise ValueError(f"{target}: missing SolidCraft preferences")
        current = json.loads(json.loads(match.group(2)))
        prefs = current.setdefault("preferences", {})
        if update_ribbon:
            prefs.update(profile["preferences"])
            current.setdefault("toolbar", {}).setdefault("panels", {}).update(profile["toolbar"]["panels"])
        else:
            for key in ("plugin_max_fuel", "plugin_max_deadline_ms"):
                if key in profile["preferences"]:
                    prefs[key] = profile["preferences"][key]
        value = json.dumps(json.dumps(current, separators=(",", ":"), ensure_ascii=False), ensure_ascii=False)
        updated = original[:match.start(2)] + value + original[match.end(2):]
        if updated != original:
            tmp = target.with_suffix(".ribbon-new")
            tmp.write_text(updated)
            tmp.replace(target)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--update-ribbon", action="store_true", help="merge the sketch layout into an existing dedicated profile")
    args = parser.parse_args()
    print(seed(args.folder, update_ribbon=args.update_ribbon))
