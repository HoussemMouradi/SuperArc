from pathlib import Path
import unittest
import numpy as np
from tools.compare import evaluate, read, ROOT, PLATES


class Comparison(unittest.TestCase):
    def setUp(self):
        self.ref = read(ROOT / "reference/comsol.csv")
        self.sim = {k: v.copy() for k, v in self.ref.items()}
        for col in [
            "peak_K",
            "moving_A",
            "lower_A",
            *PLATES,
            "mass_error_rel",
            "heat_error_J",
            "momentum_error_N_s",
            "current_error_rel",
            "power_error_rel",
            "CFL",
            "delta_K",
            "pressure_residual_rel",
            "field_age_s",
            "gas_kg",
            "min_p_Pa",
        ]:
            self.sim[col] = np.ones(96)

    def test_incomplete(self):
        self.sim["time_s"][-1] = 0.0099
        with self.assertRaises(ValueError):
            evaluate(self.sim, self.ref, 2)

    def test_sign_and_normalization(self):
        self.sim["voltage_V"] += 0.04 * max(abs(self.ref["voltage_V"]))
        a, _ = evaluate(self.sim, self.ref, 3)
        self.assertFalse(a["waveform_pass"])
        self.assertAlmostEqual(a["voltage_V"]["nrmse_pct"], 4.0)
        self.assertEqual(a["current_A"]["nrmse_pct"], 0.0)
        self.assertTrue(evaluate(self.sim, self.ref, 2)[0]["waveform_pass"])
        self.sim["voltage_V"] = abs(self.ref["voltage_V"])
        self.assertFalse(evaluate(self.sim, self.ref, 2)[0]["waveform_pass"])

    def test_original_samples(self):
        self.assertAlmostEqual(max(self.ref["current_A"]), 1364.775343382306)
        self.assertAlmostEqual(self.ref["voltage_V"][-1], -311.12077396071027)
        self.assertLess(max(abs(self.ref["kvl_V"])), 0.001)
