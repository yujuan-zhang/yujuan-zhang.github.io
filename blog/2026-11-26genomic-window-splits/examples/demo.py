"""Original synthetic teaching exercise, not a trained biological model."""
def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]))
peaks = [(100, 110), (190, 200)]
windows = [(5, 205), (95, 295)]
metrics = {"peak_overlap": overlap(*peaks),
           "input_overlap": overlap(*windows)}
assert metrics == {"peak_overlap": 0, "input_overlap": 110}
assert overlap((0, 10), (10, 20)) == 0

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
