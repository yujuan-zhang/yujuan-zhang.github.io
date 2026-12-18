"""Original synthetic teaching exercise, not a trained biological model."""
batches = [[1.,1.], [3.]*6]
naive = sum(sum(b)/len(b) for b in batches)/len(batches)
correct = sum(map(sum,batches))/sum(map(len,batches))
weighted = sum(sum(b)/sum(map(len,batches)) for b in batches)
assert naive==2 and correct==2.5 and weighted==correct
metrics = {"mean_of_means":naive,"residue_mean":correct}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
