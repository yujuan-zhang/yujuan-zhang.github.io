"""Original synthetic teaching exercise, not a trained biological model."""
calibration=[.1]*99+[10.]
q=sorted(calibration)[90] # rank 91, one-based
common_eval=[.1]*99
rare_eval=[10.]
def coverage(xs): return sum(v<=q for v in xs)/len(xs)
metrics={"overall":coverage(common_eval+rare_eval),
         "common":coverage(common_eval),"rare":coverage(rare_eval)}
assert metrics=={"overall":.99,"common":1.,"rare":0.}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
