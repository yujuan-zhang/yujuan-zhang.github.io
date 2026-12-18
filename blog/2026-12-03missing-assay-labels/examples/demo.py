"""Original synthetic teaching exercise, not a trained biological model."""
import math
labels = [1,0,None,None]
def loss(y,p=.8):
    return -y*math.log(p)-(1-y)*math.log1p(-p)
observed = [loss(y) for y in labels if y is not None]
filled = [loss(0 if y is None else y) for y in labels]
metrics = {"masked_BCE":sum(observed)/len(observed),
           "zero_filled_BCE":sum(filled)/len(filled)}
assert metrics["zero_filled_BCE"] > metrics["masked_BCE"]
assert len(observed)==2

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
