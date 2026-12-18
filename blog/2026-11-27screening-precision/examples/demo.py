"""Original synthetic teaching exercise, not a trained biological model."""
def precision(prevalence, sensitivity=.9, fpr=.01):
    tp = prevalence * sensitivity
    fp = (1-prevalence) * fpr
    return tp / (tp+fp)
metrics = {"rare_pool": precision(.001), "enriched_pool": precision(.1)}
assert .08 < metrics["rare_pool"] < .09
assert metrics["enriched_pool"] > .9

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
