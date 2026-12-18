"""Original synthetic teaching exercise, not a trained biological model."""
import math
def sigmoid(x): return 1/(1+math.exp(-x))
def grad(t): return (sigmoid(1/t)-sigmoid(2/t))/t
raw1,raw10=abs(grad(1)),abs(grad(10))
metrics={"raw_T1":raw1,"raw_T10":raw10,"T2_scaled_T10":raw10*100}
assert raw10 < raw1/20
assert raw10*100 > raw10

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
