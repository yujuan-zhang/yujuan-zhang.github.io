"""Original synthetic teaching exercise, not a trained biological model."""
x, mask = [2.,4.,0.,0.], [1,1,0,0]
def masked_mean(x, mask):
    assert len(x)==len(mask) and sum(mask)>0
    return sum(v*m for v,m in zip(x,mask))/sum(mask)
metrics = {"naive_mean": sum(x)/len(x), "masked_mean": masked_mean(x,mask)}
assert metrics == {"naive_mean":1.5,"masked_mean":3.0}
assert masked_mean([2.,4.],[1,1]) == masked_mean(x,mask)

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
