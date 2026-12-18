"""Original synthetic teaching exercise, not a trained biological model."""
import math
def survival(c,mean,sd=1):
    return .5*math.erfc((c-mean)/(sd*math.sqrt(2)))
c=2.
metrics={"mean_at_bound":-math.log(survival(c,2)),
         "mean_above_bound":-math.log(survival(c,4))}
assert metrics["mean_above_bound"]<metrics["mean_at_bound"]
assert (2-c)**2 < (4-c)**2 # point-label loss ranks the means differently

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
