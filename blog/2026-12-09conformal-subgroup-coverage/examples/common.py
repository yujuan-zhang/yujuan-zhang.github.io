from pathlib import Path
import json,hashlib,importlib.metadata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
COLORS=['#087f8c','#d54371','#7656b0','#d79126']
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','savefig.facecolor':'white'})
def save(fig,root,name):
 fig.tight_layout()
 for ext in ['png','svg']:fig.savefig(root/'figures'/f'{name}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
def setup(script):
 root=Path(script).resolve().parents[1];(root/'figures').mkdir(exist_ok=True);return root

def record(root,result,kind,inputs=None):
 result['run_date']='2026-12-18';result['data_kind']=kind
 result['versions']={}
 for n in ['numpy','pandas','scipy','scikit-learn','matplotlib','torch','biopython','anndata','rdkit']:
  try:result['versions'][n]=importlib.metadata.version(n)
  except importlib.metadata.PackageNotFoundError:pass
 if inputs:result['inputs']=[{'file':str(p.name),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in inputs]
 (root/'examples/analysis-results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2)[:2500])
