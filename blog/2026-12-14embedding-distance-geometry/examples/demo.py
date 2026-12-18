"""Original synthetic teaching exercise, not a trained biological model."""
import math
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def norm(a): return math.sqrt(dot(a,a))
def unit(a):
    assert norm(a)>0
    return [x/norm(a) for x in a]
def cosine(a,b): return dot(unit(a),unit(b))
def distance(a,b): return math.sqrt(sum((x-y)**2 for x,y in zip(a,b)))
q,a,b=[1.,0.],[10.,0.],[.8,.2]
assert distance(q,b)<distance(q,a) and cosine(q,a)>cosine(q,b)
assert abs(distance(unit(q),unit(b))**2-(2-2*cosine(q,b)))<1e-12
metrics={"cosine_A":cosine(q,a),"cosine_B":cosine(q,b)}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
