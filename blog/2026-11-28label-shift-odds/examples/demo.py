"""Original synthetic teaching exercise, not a trained biological model."""
def adjust(p, old_prior, new_prior):
    assert 0 < p < 1 and 0 < old_prior < 1 and 0 < new_prior < 1
    odds = p/(1-p) * (new_prior/(1-new_prior)) / (old_prior/(1-old_prior))
    return odds/(1+odds)
metrics = {"training_posterior": .8,
           "deployment_posterior": adjust(.8,.5,.01)}
assert abs(adjust(.8,.5,.5)-.8) < 1e-12
assert .038 < metrics["deployment_posterior"] < .04

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
