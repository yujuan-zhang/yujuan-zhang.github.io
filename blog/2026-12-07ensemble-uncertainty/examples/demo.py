"""Original synthetic teaching exercise, not a trained biological model."""
def decompose(ps):
    mean=sum(ps)/len(ps)
    within=sum(p*(1-p) for p in ps)/len(ps)
    between=sum((p-mean)**2 for p in ps)/len(ps)
    assert abs(within+between-mean*(1-mean))<1e-12
    return within,between
a,b=decompose([.5,.5]),decompose([.1,.9])
metrics={"ambiguous_within":a[0],"ambiguous_between":a[1],
         "disagree_within":b[0],"disagree_between":b[1]}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
