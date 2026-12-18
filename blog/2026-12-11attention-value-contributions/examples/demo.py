"""Original synthetic teaching exercise, not a trained biological model."""
weights,values=[.9,.1],[.1,10.]
contributions=[a*v for a,v in zip(weights,values)]
assert weights[0]>weights[1] and contributions[0]<contributions[1]
assert abs(sum(contributions)-1.09)<1e-12
metrics={"position_1_term":contributions[0],"position_2_term":contributions[1]}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
