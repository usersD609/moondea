"""Regression checks for the independent oracle comparison used in CI."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from verify_oracles import verify


class OracleContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).with_name("oracle-fixtures.json")
        cls.saved = json.loads(path.read_text(encoding="utf-8"))

    def test_tolerance(self):
        other = deepcopy(self.saved)
        other["cases"][0]["expectations"][0]["value"] += 1e-9
        verify(self.saved, other)

    def test_reject_changes(self):
        for key in ("missing", "extra", "swap", "case", "unit", "input", "output",
                    "value", "nonfinite", "changed", "panel", "seed"):
            with self.subTest(key=key):
                other = deepcopy(self.saved)
                first = other["cases"][0]
                entries = first["expectations"]
                if key == "missing":
                    entries.pop()
                elif key == "extra":
                    entries.append(entries[-1])
                elif key == "swap":
                    entries[0], entries[1] = entries[1], entries[0]
                elif key in ("case", "unit"):
                    first[key] = False  # False compares equal to the original integer 0.
                elif key in ("input", "output"):
                    row = next(row for panel in other["cases"] for row in panel[key + "s"] if 1 in row)
                    row[row.index(1)] = True
                elif key == "value":
                    entries[0]["value"] = True
                elif key == "nonfinite":
                    entries[0]["value"] = float("nan")
                elif key == "changed":
                    entries[0]["value"] += 1.0
                elif key == "panel":
                    other["cases"].pop()
                elif key == "seed":
                    other["seed"] += 1
                with self.assertRaises(ValueError):
                    verify(self.saved, other)


if __name__ == "__main__":
    unittest.main()
