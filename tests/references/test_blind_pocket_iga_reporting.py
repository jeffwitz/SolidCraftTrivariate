import importlib.util
import sys
import unittest
from pathlib import Path

import numpy as np


SCRIPT = Path(__file__).with_name("blind_pocket_iga_body.py")
SPEC = importlib.util.spec_from_file_location("blind_pocket_iga_body_reporting", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class ReferenceErrorReportingTests(unittest.TestCase):
    def test_unconverged_reference_serializes_reference_metrics_as_null(self):
        metrics = MODULE.reference_error_metrics(np.array([1.0, 4.0, 9.0]), False)
        self.assertEqual(
            metrics,
            {
                "displacement_error_l2": None,
                "energy_error_norm": None,
                "exact_energy_norm": None,
                "relative_energy_error": None,
            },
        )

    def test_converged_reference_retains_numeric_metrics(self):
        metrics = MODULE.reference_error_metrics(np.array([1.0, 4.0, 9.0]), True)
        self.assertEqual(metrics["displacement_error_l2"], 1.0)
        self.assertEqual(metrics["energy_error_norm"], 2.0)
        self.assertEqual(metrics["exact_energy_norm"], 3.0)
        self.assertAlmostEqual(metrics["relative_energy_error"], 2.0 / 3.0)


if __name__ == "__main__":
    unittest.main()
