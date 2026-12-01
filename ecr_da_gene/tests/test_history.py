from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from m2_inference.equations import solve
from m2_inference.history import record
from m3_runtime.window_replay import replay
from m1_observations.manager import prepare
from m2_inference.manager import infer
from shared.io import read_json

BASE = Path(__file__).resolve().parents[1] / "examples/minimal"


class HistoryTests(unittest.TestCase):
    def test_joint(self):
        t = read_json(BASE / "joint.json")
        r = solve(t)
        self.assertEqual(r["status"], "combined_only")
        self.assertEqual(r["constraints"][1]["product_of_powers"], {"TF1":"1","TF2":"1"})
        self.assertAlmostEqual(r["constraints"][1]["value"], 1.1)
        t["conditions"].append(dict(Y=10,R=1,active=["TF1"]))
        r = solve(t)
        self.assertEqual(r["status"], "unique")
        self.assertAlmostEqual(r["constraints"][2]["value"], 1.1)
        t["conditions"].append(dict(Y=20,R=1,active=["TF1"]))
        self.assertEqual(solve(t)["status"], "inconsistent")

    def test_history_roundtrip(self):
        bundle = prepare(BASE / "dataset.json", BASE / "task.json")
        task = read_json(BASE / "replay.json")
        with TemporaryDirectory() as folder:
            versions = {}
            for stage in ("E1","E3"):
                report = infer(bundle, read_json(BASE / ("infer_"+stage.lower()+".json")))
                versions[stage] = record(report, Path(folder))
                self.assertEqual(versions[stage], record(report, Path(folder)))
            self.assertEqual(replay(Path(folder),versions,task)["window_total"],20)
            task["occupancy"] = .8
            with self.assertRaises(ValueError):
                replay(Path(folder),versions,task)
