"""Original synthetic teaching exercise, not a trained biological model."""
def f(x,y): return x*y
base=f(0,0)
e1=f(1,0)-base
e2=f(0,1)-base
joint=f(1,1)-base
interaction=joint-e1-e2
assert e1==e2==0 and joint==interaction==1
metrics={"single_x":e1,"single_y":e2,"joint":joint,"interaction":interaction}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
