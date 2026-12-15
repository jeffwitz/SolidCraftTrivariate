"""Automatic tip selection on oblique, renamed and independent charts."""

from copy import deepcopy
import json
import os
from pathlib import Path
import random
import tempfile
import unittest

from test_tip_transition import wedge
from auto_tip import plan, certified, run


def oblique(index, rng):
    # Scaled rotation from the integer quaternion (1,2,3,4).
    matrix = ((-20, 4, 22), (20, -10, 20), (10, 28, 4))
    body = wedge(
        index % 3,
        index % 2 == 0,
        rng.randint(1, 8),
        rng.randrange(-30, 30),
        rng.randint(2, 15),
    )
    names = {p["id"]: str(rng.getrandbits(64)) for p in body["parents"]}
    for p in body["parents"]:
        p["id"] = names[p["id"]]
        for h in p["controls"]:
            h[:3] = [sum(x * y for x, y in zip(row, h)) for row in matrix]
    for link in body["interfaces"]:
        for key in ["first", "second"]:
            link[key]["parent"] = names[link[key]["parent"]]
    for boundary in body["boundary_regions"]:
        f = boundary["region"]
        f["parent"] = names[f["parent"]]
    rng.shuffle(body["parents"])
    rng.shuffle(body["interfaces"])
    return body


class Automatic(unittest.TestCase):
    def test_seeded(self):
        rng = random.Random(310629)
        for i in range(50):
            body = oblique(i, rng)
            original = deepcopy(body)
            new, report = certified(body, lambda _: True)
            self.assertEqual(body, original)
            self.assertEqual([r["status"] for r in report], ["certified"])
            self.assertEqual(plan(new)[0], [])
            self.assertEqual(new["interfaces"], body["interfaces"])
            if "TIP_AUDIT" in os.environ:
                with tempfile.TemporaryDirectory() as d:
                    src = Path(d) / "input.json"
                    src.write_text(json.dumps(body))
                    out = Path(d) / "out"
                    run(src, out, Path(os.environ["TIP_AUDIT"]).resolve())
                    self.assertEqual(json.loads((out / "body.json").read_bytes()), new)

    def test_independent_failures(self):
        rng = random.Random(84)
        a, b, c = (oblique(i, rng) for i in range(3))
        c["interfaces"][0]["orientation"]["swap"] = True
        combined = dict(a)
        for k in ("interfaces", "parents", "boundary_regions"):
            combined[k] = a[k] + b[k] + c[k]

        def audit(trial):
            return trial["parents"][:3] == a["parents"]

        derived, report = certified(combined, audit)
        self.assertEqual(
            sorted(r["status"] for r in report), ["certified", "skipped", "skipped"]
        )
        self.assertEqual(derived["parents"][:3], a["parents"])
        self.assertNotEqual(derived["parents"][3:6], b["parents"])
        self.assertEqual(derived["parents"][6:], c["parents"])

    def test_no_target(self):
        body = wedge(0, False, 1, 0)
        body["interfaces"] = []
        self.assertEqual(plan(body), ([], []))
