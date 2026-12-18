"""Original synthetic teaching exercise, not a trained biological model."""
import math
z, y = [4.,2.,-1.,-3.], [1,0,1,0]
def nll(t):
    return sum(max(v/t,0)-a*v/t+math.log1p(math.exp(-abs(v/t)))
               for v,a in zip(z,y))/len(y)
temps = [i/10 for i in range(1,101)]
best = min(temps,key=nll)
assert nll(best) < nll(1)
assert [v>0 for v in z] == [v/best>0 for v in z]
metrics = {"before_NLL": nll(1), "fitted_validation_NLL": nll(best)}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
