import json
from pathlib import Path
import shutil
import tempfile
import unittest

from m1_observations.manager import prepare

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/minimal"


class M1Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name) / "data"
        shutil.copytree(EXAMPLE, self.base)
        self.dataset = self.base / "dataset.json"
        self.task = self.base / "task.json"

    def records(self):
        return prepare(self.dataset, self.task)["observations"]

    def test_join_and_window(self):
        rows = self.records()
        self.assertEqual(len(rows), 7)
        self.assertEqual(len({r["id"] for r in rows}), 7)
        occ, state = rows[2:4]
        self.assertEqual(occ["source"], state["source"])
        self.assertEqual((occ["value"], state["value"]), (0.3, 0.6))
        self.assertEqual(state["raw_values"]["denominator"], 100)
        self.assertEqual(len(state["destinations"]), 3)
        self.assertEqual(rows[4]["value"], 1.4)
        self.assertEqual(rows[-1]["value"], 20)
        self.assertEqual(rows[-1]["window_mean_per_tick"]["value"], 2)

    def test_only_smf_and_missing(self):
        data = json.loads(self.dataset.read_text())
        data["tables"] = data["tables"][:1]
        self.dataset.write_text(json.dumps(data))
        task = json.loads(self.task.read_text())
        task.update(target="E1", allowed_tables=["smf_counts"])
        self.task.write_text(json.dumps(task))
        path = self.base / "smf_counts.csv"
        path.write_text(path.read_text().replace("100,30,30", "0,0,0").replace("100,60,30", "100,60,NA"))
        rows = self.records()
        self.assertEqual(len(rows), 4)
        self.assertIsNone(rows[0]["value"])
        self.assertEqual(rows[0]["missing_reason"], "zero_denominator")
        self.assertEqual(rows[2]["missing_reason"], "missing_numerator")

    def test_relative_signals(self):
        data = json.loads(self.dataset.read_text())
        out = data["tables"][0]["outputs"][0]
        out.update(quantity="occupancy_signal", columns={"value": "occupied"},
                   unit_or_scale="arbitrary units", normalization="reference sample")
        del out["denominator_definition"]
        data["tables"][-1]["outputs"][-1]["quantity"] = "nascent_signal"
        self.dataset.write_text(json.dumps(data))
        rows = self.records()
        self.assertEqual(rows[0]["value"], 30)
        self.assertEqual(rows[0]["unit_or_scale"], "arbitrary units")
        self.assertNotIn("window_mean_per_tick", rows[-1])
