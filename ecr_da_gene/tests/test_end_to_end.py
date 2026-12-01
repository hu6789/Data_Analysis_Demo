from pathlib import Path
import unittest
from tempfile import TemporaryDirectory
from m1_observations.manager import prepare
from m2_inference.history import record
from m2_inference.manager import infer
from m3_runtime.challenge import challenge
from shared.io import read_json

BASE = Path(__file__).resolve().parents[1] / "examples"


class ChallengeTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        train = BASE / "minimal"
        bundle = prepare(train/"dataset.json", train/"task.json")
        self.versions = {}
        for stage in ("E1","E3"):
            report = infer(bundle, read_json(train/("infer_"+stage.lower()+".json")))
            self.versions[stage] = record(report, self.folder)
        hold = BASE/"holdout"
        self.config = read_json(hold/"challenge.json")
        self.bundle = prepare(hold/"dataset.json", hold/"task.json")

    def score(self):
        return challenge(self.folder,self.versions,self.config,self.bundle)

    def test_independent_prediction(self):
        score = self.score()
        self.assertEqual(score["window_total_predicted"],16)
        self.assertEqual(score["signed_error"],1)
        self.bundle["observations"][0]["value"] = 0
        score = self.score()
        self.assertEqual(score["window_total_predicted"],16)
        self.assertIsNone(score["relative_error"])

    def test_training_sample_rejected(self):
        self.bundle["observations"][0]["identity"]["sample"] = "R1"
        with self.assertRaisesRegex(ValueError,"fitting evidence"):
            self.score()

    def test_shifted_window_rejected(self):
        self.bundle["observations"][0]["time"]["ticks"] = dict(start=0,end=10)
        with self.assertRaisesRegex(ValueError,"window mismatch"):
            self.score()
