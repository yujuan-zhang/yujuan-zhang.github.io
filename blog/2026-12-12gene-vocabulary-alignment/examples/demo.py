"""Original synthetic teaching exercise, not a trained biological model."""
vocabulary=["G1","G2","G3"]
arrivals=[("G3",3),("G1",1),("G2",2)]
assert len({name for name,_ in arrivals})==len(arrivals)
lookup=dict(arrivals)
ordered=[lookup[g] for g in vocabulary]
coef=[1,10,100]
wrong=sum(v*c for (_,v),c in zip(arrivals,coef))
right=sum(v*c for v,c in zip(ordered,coef))
assert wrong==213 and right==321
metrics={"arrival_order_output":wrong,"vocabulary_order_output":right}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
