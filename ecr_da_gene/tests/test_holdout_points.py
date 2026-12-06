import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


class HoldoutTests(unittest.TestCase):
    def test_blind_cli_and_saved_score(self):
        cases = [
            ("promoter_ATAC","timeseriespeak_106814",1.0565651193570744,0.9758820823663117,
             1.0310829688337924,0.07304531203775677,0.047563161514474706),
            ("SRR107_ATAC","timeseriespeak_106847",1.0112748931534121,1.0962940101639562,
             1.1086546079932806,0.00452632712173151,0.092853387718137)]
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            source = dict(held_out="6H",RNA_training_times=["NT","0.5H","1H","2H"],
                          DR_rule="median(Y_rel / ATAC_rel) over 0.5H, 1H, 2H",branches={})
            for name, feature, b1, dr, *_ in cases:
                source["branches"][name] = dict(ATAC_feature=feature,B1_proxy_6h=b1,DR_locked=dr,
                                                predicted_Y_6h=999,baseline_Y_if_DR_1=999)
            path = folder/"prediction_6h.json"
            path.write_text(json.dumps(source))
            def run(command):
                subprocess.run([sys.executable,str(ROOT/"run.py"),command,"--case-dir",tmp],
                               check=True,capture_output=True)
            run("predict-6h")
            pred = json.loads((folder/"m3_prediction_6h.json").read_text())
            path.unlink()
            (folder/"score_6h.json").write_text(json.dumps(dict(observed_Y_6h=1.1041282808715491)))
            run("score-6h")
            scored = json.loads((folder/"m3_score_6h.json").read_text())
            for name, _, _, _, y, err, base_err in cases:
                self.assertAlmostEqual(pred["branches"][name]["predicted_Y_6h"],y,places=14)
                self.assertAlmostEqual(scored["branches"][name]["absolute_error"],err,places=14)
                self.assertAlmostEqual(scored["branches"][name]["baseline_absolute_error"],base_err,places=14)
