"""Original synthetic teaching exercise, not a trained biological model."""
eta, w = .1, 9.
q = w*eta/(1-eta+w*eta)
recovered = q/(w-(w-1)*q)
assert abs(q-.5) < 1e-12
assert abs(recovered-eta) < 1e-12
metrics = {"true_probability": eta, "weighted_optimum": q,
           "inverse_check": recovered}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
