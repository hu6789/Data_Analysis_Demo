import json
import shutil
import tempfile
import unittest
from pathlib import Path

from shared.contracts import validate, validate_task

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/minimal"


class ContractTests(unittest.TestCase):
    def test_example(self):
        self.assertEqual(validate(EXAMPLE / "dataset.json", EXAMPLE / "task.json"),
                         {"smf_counts": 2, "mark_signal": 1, "nascent_window": 1})

    def test_column_diagnostic(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder) / "example"
            shutil.copytree(EXAMPLE, base)
            path = base / "dataset.json"
            path.write_text(path.read_text().replace('"numerator": "occupied"', '"numerator": "typo"'))
            with self.assertRaisesRegex(ValueError, "smf_counts.csv.*typo"):
                validate(path, base / "task.json")

    def test_parameter_kinds(self):
        task = json.loads((EXAMPLE / "task.json").read_text())
        task["conditions"] = ["a", "b"]
        for spec in ({"kind": "reference", "value": 1},
                     {"kind": "shared_unknown", "symbol": "resource_ab"}, {"kind": "unknown"}):
            task["parameters"] = {group: {"R": spec} for group in task["conditions"]}
            validate_task(task, {"nascent_window"})
        task["parameters"]["a"] = {"R": {"kind": "unknown", "value": 1}}
        with self.assertRaises(ValueError):
            validate_task(task, {"nascent_window"})
