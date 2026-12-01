import unittest
from pathlib import Path

from m1_observations.manager import prepare
from m2_inference.manager import infer
from shared.io import read_json

BASE = Path(__file__).resolve().parents[1] / "examples/minimal"


class InferenceTests(unittest.TestCase):
    def setUp(self):
        self.bundle = prepare(BASE / "dataset.json", BASE / "task.json")

    def run_segment(self, target):
        task = read_json(BASE / ("infer_" + target + ".json"))
        self.bundle["observations"] = [r for r in self.bundle["observations"]
                                       if r["source"]["table"] in task["allowed_tables"]]
        return infer(self.bundle, task)

    def test_smf_only(self):
        report = self.run_segment("e1")
        self.assertEqual(report["result"]["window_net_change"], .3)
        self.assertEqual(len(report["evidence"]), 3)

    def test_pulse_only(self):
        result = self.run_segment("e3")["result"]
        self.assertEqual(result["window_mean_U"], 2)
        self.assertEqual(result["reconstructed_window_total"], 20)

    def test_unknown_resource(self):
        task = read_json(BASE / "infer_e3.json")
        task["parameters"]["exposed"]["R"] = {"kind":"unknown"}
        self.assertEqual(infer(self.bundle, task)["status"], "underdetermined")

    def test_missing_scale_and_duplicate(self):
        task = read_json(BASE / "infer_e3.json")
        row = self.bundle["observations"][-1]
        self.bundle["observations"].append(row.copy())
        self.assertEqual(infer(self.bundle, task)["status"], "unmatched")
        self.bundle["observations"].pop()
        row["normalization"] = "per cell"
        self.assertEqual(infer(self.bundle, task)["status"], "unmatched")
