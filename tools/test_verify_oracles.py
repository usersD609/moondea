"""Regression checks for the independent oracle comparison used in CI."""
from copy import deepcopy
import json
import re
from pathlib import Path
import unittest

from verify_oracles import verify


class OracleContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).with_name("oracle-fixtures.json")
        cls.saved = json.loads(path.read_text(encoding="utf-8"))

    def test_moonbit_assertions_match_saved_panels(self):
        # CI regenerates into the checkout *after* this test. Check the actual
        # committed calls and constants too, not only the two JSON files.
        source = Path(__file__).resolve().parents[1] / "oracle_wbtest.mbt"
        blocks = source.read_text(encoding="utf-8").split("///|")[1:]
        self.assertEqual(len(blocks), 32)
        for i, block in enumerate(blocks):
            panel = self.saved["cases"][i]
            x, y, unit = panel["inputs"], panel["outputs"], panel["unit"]
            labels = [f"u{k}" for k in range(len(x))]
            rows = ",".join(map(json.dumps, (labels, x, y)))
            expected = [f'test "independent HiGHS fixture {i:02}" {{',
                        f"let d=Dataset::new({rows}).unwrap()"]
            for item in panel["expectations"]:
                args = f'd,{unit},d,{item["returns"]}'
                call = {
                    "input": f"input_radial({args}).unwrap().factor",
                    "output": f"output_radial({args}).unwrap().factor",
                    "additive": f"additive({args}).unwrap().normalized_gain",
                    "directional": f"directional({args},{[1.0]*len(x[0])},{[1.0]*len(y[0])}).unwrap().distance",
                }[item["model"]]
                expected.append(f'near({call},{item["value"]})')
            # moon fmt inserts whitespace and trailing commas in multiline calls.
            actual = re.sub(r",(?=[)\]])", "", "".join(block.split()))
            self.assertEqual(actual, "".join(("".join(expected) + "}").split()), i)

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
