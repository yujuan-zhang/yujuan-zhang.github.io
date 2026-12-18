"""Original synthetic teaching exercise, not a trained biological model."""
train = {"A": "AAAAAAAAAA", "B": "CCCCCCCCCC"}
test = {"query_A": "AAAAAAAAAT", "query_B": "CCCCCCCCCC"}
def identity(a, b):
    assert len(a) == len(b)
    return sum(x == y for x, y in zip(a, b)) / len(a)
metrics = {name: max(identity(seq, ref) for ref in train.values())
           for name, seq in test.items()}
assert metrics == {"query_A": 0.9, "query_B": 1.0}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
