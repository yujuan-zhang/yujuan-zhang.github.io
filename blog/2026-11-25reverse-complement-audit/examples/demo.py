"""Original synthetic teaching exercise, not a trained biological model."""
def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
def transform(profile):
    plus, minus = profile
    return [minus[::-1], plus[::-1]]
x = [[1, 2, 3, 4], [5, 6, 7, 8]]
y = transform(x)
assert transform(y) == x
s = "AACG"
assert min(s, rc(s)) == min(rc(s), rc(rc(s)))
metrics = {"before_plus_left": x[0][0], "after_plus_left": y[0][0]}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
