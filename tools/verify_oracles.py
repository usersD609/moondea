"""Compare the complete DEA fixture contract, not just a common prefix."""
import json
import math
import sys
from pathlib import Path


def finite_number(v):
    # In Python, bool is a subclass of int and compares equal to 0 or 1.
    return type(v) in (int, float) and math.isfinite(v)


def verify(saved, generated):
    models = [(scale, mode) for scale in ("CRS", "VRS", "NIRS", "NDRS")
              for mode in ("input", "output", "additive", "directional")]
    for doc in (saved, generated):
        if type(doc["seed"]) is not int or doc["seed"] != 6092026 or len(doc["cases"]) != 32:
            raise ValueError("wrong fixture seed or number of panels")
    for i in range(32):
        left, right = saved["cases"][i], generated["cases"][i]
        if left["case"] != i or any(left[k] != right[k] for k in ("case", "unit", "inputs", "outputs")):
            raise ValueError(f"panel {i}: different data or unit")
        for panel in (left, right):
            if type(panel["case"]) is not int or type(panel["unit"]) is not int:
                raise ValueError(f"panel {i}: expected integer identifiers")
            for matrix in (panel["inputs"], panel["outputs"]):
                if not all(finite_number(v) for row in matrix for v in row):
                    raise ValueError(f"panel {i}: expected finite measurements")
            keys = [(v["returns"], v["model"]) for v in panel["expectations"]]
            if keys != models:
                raise ValueError(f"panel {i}: missing, extra or reordered models")
        for j, key in enumerate(models):
            x, y = (panel["expectations"][j]["value"] for panel in (left, right))
            if not all(finite_number(v) for v in (x, y)):
                raise ValueError(f"panel {i} {key}: expected finite numbers")
            if not math.isclose(x, y, rel_tol=1e-7, abs_tol=1e-7):
                raise ValueError(f"panel {i} {key}: {x} != {y}")


if __name__ == "__main__":
    saved_path, generated_path = sys.argv[1:]
    verify(*(json.loads(Path(f).read_text(encoding="utf-8")) for f in (saved_path, generated_path)))
    print("Verified 32 panels and all 512 independent HiGHS expectations")
