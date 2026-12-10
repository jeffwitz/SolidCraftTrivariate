"""Regression cases for whole-side semantic selection with rational controls."""
import copy
import json
from pathlib import Path
import random
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"/"native_analysis"))
from resolve_job import resolve


class BoundarySelection(unittest.TestCase):
    def setUp(self):
        data = ROOT / "tests/references/gismo"
        self.body, self.geometry, self.boundary = [
            json.loads((data / name).read_bytes()) for name in
            ("asymmetric_native_body.json", "geometry-map.json", "boundary-map.json")]
        self.job = json.loads((ROOT / "tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json").read_bytes())
        self.job["supports"][0]["select"] = {"feature":"outer-zeta-parent-0-False"}
        self.job["loads"][0]["select"] = {"feature":"outer-alpha-parent-0-True"}

    def test_patch_and_side_are_independent_of_physical_frame(self):
        rng = random.Random(351107)
        for _ in range(50):
            body = copy.deepcopy(self.body)
            axes = rng.sample(range(3),3)
            offset = [rng.randrange(-500,500) for _ in axes]
            scale = rng.randrange(1,20)
            for parent in body["parents"]:
                for h in parent["controls"]:
                    h[:3] = [scale*h[a]+v*h[3] for a,v in zip(axes,offset)]
            r = resolve(body,self.geometry,self.boundary,self.job)
            self.assertEqual((r["supports"][0]["patch"],r["supports"][0]["side"]),(1,"u0"))
            self.assertEqual((r["loads"][0]["patch"],r["loads"][0]["side"]),(0,"u1"))

    def test_missing_plane_and_partial_region_refused(self):
        self.job["loads"][0]["select"]["plane"] = {"axis":2,"coordinate_mm":99999}
        with self.assertRaisesRegex(ValueError,"empty mechanical face"):
            resolve(self.body,self.geometry,self.boundary,self.job)
        del self.job["loads"][0]["select"]["plane"]
        target = self.job["loads"][0]["select"]["feature"]
        region = next(r for r in self.boundary["design_boundary_regions"] if r["feature"]==target)
        region["side"]["domain"][0][0] = [1,11]
        with self.assertRaisesRegex(ValueError,"partial boundary"):
            resolve(self.body,self.geometry,self.boundary,self.job)


if __name__ == "__main__":
    unittest.main()
