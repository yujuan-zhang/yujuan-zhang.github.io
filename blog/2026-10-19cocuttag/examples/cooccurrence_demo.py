"""Synthetic binary calls, not experimental chromatin data. Python 3 stdlib."""
import json
from pathlib import Path
populations = {
    "together": [(1, 1)] * 50 + [(0, 0)] * 50,
    "independent": [(1, 1), (1, 0), (0, 1), (0, 0)] * 25,
    "apart": [(1, 0)] * 50 + [(0, 1)] * 50,
}
results = {}
for name, cells in populations.items():
    n = len(cells)
    a = sum(x for x, y in cells) / n
    b = sum(y for x, y in cells) / n
    joint = sum(x * y for x, y in cells) / n
    results[name] = {"cells": n, "A": a, "B": b, "A_and_B": joint}
    assert a == b == 0.5
assert [r["A_and_B"] for r in results.values()] == [0.5, 0.25, 0.0]
output = Path(__file__).with_name("results.json")
output.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
