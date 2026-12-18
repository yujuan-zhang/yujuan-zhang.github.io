"""Original synthetic teaching exercise, not a trained biological model."""
import math
def f(x): return 1/(1+math.exp(-10*x))
def derivative(x):
    p=f(x)
    return 10*p*(1-p)
n=10000
ig=sum(derivative((i+.5)/n) for i in range(n))/n
change=f(1)-f(0)
assert abs(ig-change)<1e-6
metrics={"endpoint_gradient":derivative(1),"integrated_attribution":ig,
         "output_difference":change}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
