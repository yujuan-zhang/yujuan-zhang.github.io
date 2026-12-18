"""Original synthetic teaching exercise, not a trained biological model."""
import math
pt = [.99,.5,.01]
bce = [-math.log(p) for p in pt]
focal = [-(1-p)**2*math.log(p) for p in pt]
assert focal[0]/bce[0] < .001
assert focal[2] > focal[1] > focal[0]
metrics = {"easy_focal":focal[0],"ambiguous_focal":focal[1],"hard_focal":focal[2]}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
