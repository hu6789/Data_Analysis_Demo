from pathlib import Path
import unittest

from m1_observations.manager import prepare
from m3_runtime.manager import invert, simulate
from shared.io import read_json

BASE = Path(__file__).resolve().parents[1] / "examples/minimal"


class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.task = read_json(BASE / "runtime.json")
        self.bundle = prepare(BASE / "dataset.json", BASE / "task.json")

    def test_measured_and_replay(self):
        a, b = simulate(self.task, self.bundle)["trace"]
        self.assertEqual((a["M"], a["U"], a["V"], a["Y"]), (.6, 10, 11, 8.8))
        self.assertEqual((b["previous_state"], b["M"], b["Y"]), (.6, .7, 11))

    def test_inverse(self):
        result = invert(read_json(BASE / "inverse.json"))
        self.assertEqual(result["solution"], {"V": 11, "U": 10})

    def test_unknown_resource_is_local(self):
        self.task["steps"][0]["R"] = {"kind": "unknown"}
        a, b = simulate(self.task, self.bundle)["trace"]
        self.assertEqual(a["V"], 11)
        self.assertIsNone(a["Y"])
        self.assertEqual(b["Y"], 11)

    def test_wrong_time(self):
        self.task["start_tick"] = 1
        with self.assertRaisesRegex(ValueError, "time mismatch"):
            simulate(self.task, self.bundle)

    def test_zero_factor(self):
        task = read_json(BASE / "inverse.json")
        task["R"]["value"] = 0
        with self.assertRaises(ValueError):
            invert(task)
        task["Y"]["value"] = 0
        self.assertIsNone(invert(task)["solution"]["V"])
