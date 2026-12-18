"""Original synthetic teaching exercise, not a trained biological model."""
P=[[.5,.5,0],[1/3,1/3,1/3],[0,.5,.5]]
x=[1.,0.,0.]
ranges=[max(x)-min(x)]
for _ in range(10):
    x=[sum(a*b for a,b in zip(row,x)) for row in P]
    ranges.append(max(x)-min(x))
assert ranges[-1]<.01 and all(abs(sum(row)-1)<1e-12 for row in P)
metrics={"initial_range":ranges[0],"after_1_step":ranges[1],"after_10_steps":ranges[-1]}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
