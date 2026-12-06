from tempfile import TemporaryDirectory
from pathlib import Path
import unittest
from shared.io import read_json
from m3_runtime.manager import simulate


class PromoterTests(unittest.TestCase):
    def test_exact_only(self):
        task = read_json(Path(__file__).resolve().parents[1]/"examples/promoter/runtime.json")
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"fixture.csv"
            path.write_text("gene,mark,npe_bp,relative_activity,reference,background,source,value_kind\n"
                            "HNRNPAB,H3K4me3,35,.62,matched naked DNA,TFIID-dependent in vitro,Fig. 1C,approximate figure readout\n")
            task["table"]["file"] = str(path)
            query = task["steps"][1]
            task["steps"] = [query]
            task["steps"].extend([dict(query,npe_bp=36),dict(query,mark="other")])
            match, pos, mark = simulate(task)["trace"]
            self.assertEqual(match["relative_G4"], .62)
            self.assertTrue(match["approximate"])
            self.assertEqual(match["line"], 2)
            self.assertIsNone(pos["relative_G4"])
            self.assertIsNone(mark["relative_G4"])
