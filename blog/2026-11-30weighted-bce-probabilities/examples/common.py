"""Shared utilities, bundled locally with each independently runnable article."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/bio-blog-matplotlib')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import json,hashlib,platform,importlib.metadata
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import expit
from sklearn.datasets import load_breast_cancer
from sklearn.model_selection import train_test_split
from sklearn.metrics import log_loss,brier_score_loss,roc_auc_score,accuracy_score,confusion_matrix
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from scipy.optimize import minimize_scalar
C=['#007c91','#d53e80','#e89024','#4751a0','#229b72','#82549d','#784d37','#87909a']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlepad':12,'savefig.facecolor':'white','axes.facecolor':'white','figure.facecolor':'white','svg.fonttype':'none'})
def prepare():
 root=Path(__file__).resolve().parent.parent
 (root/'figures').mkdir(exist_ok=True)
 return root

def save(fig,root,name):
 fig.savefig(root/'figures'/f'{name}.png',dpi=170,bbox_inches='tight');fig.savefig(root/'figures'/f'{name}.svg',bbox_inches='tight');plt.close(fig)
def write_result(root,results,source=None):
 results['versions']={k:importlib.metadata.version(k) for k in ['numpy','pandas','scipy','scikit-learn','matplotlib']}
 results['python']=platform.python_version();results['executed_date']='2026-12-17'
 if source:
  p=Path(source);results['input_sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
 (root/'examples'/'analysis-results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
 print(json.dumps(results,indent=2,allow_nan=False))
def clinical(root):
 d=load_breast_cancer();X=d.data;y=(d.target==0).astype(int);idx=np.arange(len(y))
 fit,hold=train_test_split(idx,test_size=.3,stratify=y,random_state=17)
 train,cal=train_test_split(fit,test_size=.25,stratify=y[fit],random_state=18)
 split=np.full(len(y),'train',dtype=object);split[cal]='calibration';split[hold]='test'
 frame=pd.DataFrame(X,columns=d.feature_names);frame.insert(0,'row_id',idx);frame['malignant']=y;frame['split']=split
 frame.to_csv(root/'examples'/'input-wdbc.csv',index=False)
 assert not (set(train)&set(cal) or set(train)&set(hold) or set(cal)&set(hold))
 return X,y,train,cal,hold

def metrics(y,p):
 return {'nll':float(log_loss(y,p,labels=[0,1])),'brier':float(brier_score_loss(y,p)),'auroc':float(roc_auc_score(y,p)),'accuracy_at_half':float(accuracy_score(y,p>=.5))}
def bins(y,p,n=6):
 ids=np.minimum((p*n).astype(int),n-1);rows=[]
 for k in range(n):
  m=ids==k;count=int(m.sum())
  if not count:continue
  f=float(y[m].mean());z=1.96;den=1+z*z/count;ctr=(f+z*z/(2*count))/den;rad=z*np.sqrt(f*(1-f)/count+z*z/(4*count*count))/den
  rows.append([float(p[m].mean()),f,count,ctr-rad,ctr+rad])
 return np.array(rows)
RELIABILITY_TABLES={}
def reliability(ax,y,p,label,color):
 b=bins(y,p);ax.errorbar(b[:,0],b[:,1],yerr=[np.maximum(0,b[:,1]-b[:,3]),np.maximum(0,b[:,4]-b[:,1])],fmt='o-',color=color,label=label,capsize=2,ms=4,lw=1.5)
 table=pd.DataFrame(b,columns=['mean_probability','observed_fraction','n','wilson_lower','wilson_upper']);table.insert(0,'model',label);RELIABILITY_TABLES[label]=table
 pd.concat(RELIABILITY_TABLES.values(),ignore_index=True).to_csv(prepare()/'examples'/'reliability-bins.csv',index=False)
 ax.plot([0,1],[0,1],'--',color='#bbb',lw=1);ax.set(xlim=(-.04,1.04),ylim=(-.06,1.1),xlabel='Mean predicted P(malignant)',ylabel='Observed malignant fraction');return b

def pbmc(path):
 import anndata as ad
 a=ad.read_h5ad(path)
 assert a.n_obs==2638 and a.n_vars==1838 and a.raw is not None,'Use the documented Scanpy/cellxgene processed artifact.'
 assert 'louvain' in a.obs and 'X_pca' in a.obsm and 'X_umap' in a.obsm
 return a

def neighbors(X,k=20,metric='euclidean'):
 from sklearn.neighbors import NearestNeighbors
 ids=NearestNeighbors(n_neighbors=k+1,metric=metric,n_jobs=1).fit(X).kneighbors(X,return_distance=False)
 out=np.array([row[row!=i][:k] for i,row in enumerate(ids)])
 assert out.shape==(len(X),k) and not np.any(out==np.arange(len(X))[:,None]);return out

def umap_points(ax,coords,values,title,**kw):
 sc=ax.scatter(coords[:,0],coords[:,1],c=values,s=5,rasterized=True,linewidths=0,**kw);ax.set_title(title);ax.set(xticks=[],yticks=[],xlabel='Fixed tutorial UMAP 1',ylabel='UMAP 2');return sc
