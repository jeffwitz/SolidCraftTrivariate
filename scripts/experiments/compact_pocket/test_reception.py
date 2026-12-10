"""Small analytic and negative checks for the witness-only admission profile."""

import copy
import json
from pathlib import Path
import unittest

from certificate import certify_parent
from solve import validate_job

FIXTURES = (
    Path(__file__).resolve().parents[3] / "tests/regressions/pocket_source_domain"
)


class WitnessProfile(unittest.TestCase):
    def setUp(self):
        self.body = json.loads((FIXTURES / "compact.json").read_text())["body"]
        self.center = next(p for p in self.body["parents"] if p["degrees"] == [2, 2, 1])
        self.job = json.loads((FIXTURES / "mechanical_job.json").read_text())

    def test_exact_certificates(self):
        for raw in self.body["parents"]:
            singular = raw is self.center
            for proof in certify_parent(raw, singular):
                self.assertEqual(proof["vanishing_order"], int(singular))
                self.assertEqual(len(proof["inward_slopes"]), 4 if singular else 0)

    def test_undeclared_rails_are_refused(self):
        with self.assertRaises(ValueError):
            certify_parent(self.center, False)

    def test_extra_rank_loss_is_refused(self):
        for control in self.center["controls"]:
            control[1] = 0
        with self.assertRaises((ValueError, TypeError)):
            certify_parent(self.center, True)

    def test_job_contract(self):
        validate_job(self.job)
        for key, value in [
            ("formulation", "mixed"),
            ("pressure", 1),
            ("plan", {"schema": "unknown"}),
        ]:
            with self.assertRaises(ValueError):
                validate_job(dict(self.job, **{key: value}))
        for key, extra in [
            ("supports", {"values": [1, 1, 1]}),
            ("loads", {"pressure": 1}),
        ]:
            new = copy.deepcopy(self.job)
            new[key][0].update(extra)
            with self.assertRaises(ValueError):
                validate_job(new)


if __name__ == "__main__":
    unittest.main()
