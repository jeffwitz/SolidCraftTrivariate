"""The local volume export and the paired study must remain independent."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from package_solidcraft_plugin import design_ribbon, fieldcraft_ribbon  # noqa: E402
from solidcraft_compact_profile import seed  # noqa: E402


class PairedDesign(unittest.TestCase):
    def test_model_entries_and_guest_boundaries(self):
        manifest = ROOT / "plugins/solidcraft-trivariate/plugin.json"
        build, launch = (json.loads(manifest.read_text()) for _ in range(2))
        design_ribbon(build)
        fieldcraft_ribbon(launch)
        self.assertNotEqual(build["id"], launch["id"])
        icons = set()
        for package in (build, launch):
            entries = [e for e in package["runtime"]["entries"] if e["name"] == "snapshot-timeline"]
            self.assertEqual(len(entries), 1)
            entry, = entries
            self.assertEqual(entry["slots"][0]["name"], "Model")
            icon = entry["input_schema"]["x-solidcraft-icon"]
            self.assertTrue((manifest.parent / icon).is_file())
            icons.add(icon)
        self.assertEqual(len(icons), 2)
        guest = launch["runtime"]
        self.assertEqual(guest["commands"], ["plugin.preview", "timeline.export_script"])
        self.assertFalse(guest["permissions"]["files"][0]["read"])
        self.assertTrue(guest["permissions"]["files"][0]["write"])
        self.assertFalse(guest["entries"][0]["input_schema"]["properties"]["new_study"]["default"])

    def test_contact_review_is_opt_in_on_the_design_button_only(self):
        manifest = ROOT / "plugins/solidcraft-trivariate/plugin.json"

        def properties(data):
            entry = next(
                row for row in data["runtime"]["entries"]
                if row["name"] == "snapshot-timeline"
            )
            return entry["input_schema"]["properties"]

        standard, build, launch, previous = (json.loads(manifest.read_text()) for _ in range(4))
        self.assertEqual(properties(standard)["review_contacts"]["type"], "boolean")
        design_ribbon(build)
        self.assertEqual(set(properties(build)), {"review_contacts"})
        self.assertIs(properties(build)["review_contacts"]["default"], True)
        properties(standard)["review_contacts"].pop("default")
        design_ribbon(standard)
        self.assertIs(properties(standard)["review_contacts"]["default"], False)
        self.assertEqual(build["runtime"]["limits"], standard["runtime"]["limits"])
        fieldcraft_ribbon(launch)
        self.assertEqual(set(properties(launch)), {"new_study"})
        # Packaging an earlier guest must not invent an unsupported switch.
        del properties(previous)["review_contacts"]
        design_ribbon(previous)
        self.assertEqual(properties(previous), {})

    def test_paired_folders_cannot_overlap(self):
        with tempfile.TemporaryDirectory() as folder:
            profile = Path(folder)
            target = profile / "companion"
            for v in [profile, target, target / "volumes"]:
                cmd = [sys.executable, str(ROOT / "scripts/prepare_design_ribbon.py"),
                       "missing.zip", str(profile), str(v), "--with-fieldcraft", "other.zip"]
                result = subprocess.run(cmd, capture_output=True, text=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn("separate private directories", result.stderr)
            self.assertEqual(list(profile.iterdir()), [])

    def test_show_model_in_the_design_profile_preserves_prior_settings(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            target = seed(path)
            def preferences():
                return json.loads(json.loads(target.read_text())["solidcraft.prefs"])["preferences"]
            self.assertIn("MODEL", preferences()["hidden_toolbar_tabs"])
            before = json.loads(target.read_text())
            before["extra"] = "untouched"
            target.write_text(json.dumps(before))
            seed(path, update_ribbon=True, show_model=True)
            self.assertNotIn("MODEL", preferences()["hidden_toolbar_tabs"])
            self.assertEqual(json.loads(target.read_text())["extra"], "untouched")


if __name__ == "__main__":
    unittest.main()
