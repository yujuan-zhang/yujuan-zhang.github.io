"""Original synthetic teaching exercise, not a trained biological model."""
import math
from fractions import Fraction
def threshold(scores, alpha=Fraction(1,10)):
    k=math.ceil((len(scores)+1)*(1-alpha))
    return sorted(scores)[k-1] if k<=len(scores) else math.inf
scores=list(range(1,10))
assert threshold(scores)==9
assert math.isinf(threshold([1,2,3,4]))
metrics={"interpolated_90_percentile":8.2,"finite_sample_threshold":threshold(scores)}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
