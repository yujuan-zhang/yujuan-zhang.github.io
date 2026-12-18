"""Original synthetic teaching exercise, not a trained biological model."""
import math
scores=[2.,2.,0.]
weights=[math.exp(s-max(scores)) for s in scores]
prob=[w/sum(weights) for w in weights]
loss=-math.log(prob[0])
without=-math.log(math.exp(2)/(math.exp(2)+math.exp(0)))
assert prob[1]>0 and without<loss
metrics={"with_similar_negative":loss,"without_similar_negative":without}

import json, csv
from pathlib import Path
base = Path(__file__).resolve().parent
assert metrics and all(isinstance(v,(int,float)) for v in metrics.values())
(base/'results.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
with (base/'metrics.csv').open('w',newline='') as stream:
    writer=csv.writer(stream); writer.writerow(['label','value']); writer.writerows(metrics.items())
print(json.dumps(metrics,indent=2,allow_nan=False))
