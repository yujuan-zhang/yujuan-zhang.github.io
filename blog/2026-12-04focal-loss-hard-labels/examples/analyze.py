from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize, check_grad
from sklearn.datasets import load_breast_cancer
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, brier_score_loss, accuracy_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
d=load_breast_cancer(); y=(d.target==0).astype(int)
train,test=train_test_split(np.arange(len(y)),test_size=.30,stratify=y,random_state=17)
sc=StandardScaler().fit(d.data[train]); X=np.c_[np.ones(len(train)),sc.transform(d.data[train])]; Xt=np.c_[np.ones(len(test)),sc.transform(d.data[test])]
pd.DataFrame({'row_id':np.arange(len(y)), 'split':np.where(np.isin(np.arange(len(y)),train),'train','test')}).to_csv(ROOT/'examples/split.csv',index=False)
def objective(w,X,y,gamma):
    s=2*y-1; u=s*(X@w); p=expit(u); logp=-np.logaddexp(0,-u); q=expit(-u)
    loss=-(q**gamma)*logp
    derivative=(q**gamma)*(gamma*p*logp-q)*s
    return loss.mean()+.005*np.dot(w[1:],w[1:]),X.T@derivative/len(y)+np.r_[0,.01*w[1:]]
err=check_grad(lambda w:objective(w,X[:20],y[train][:20],2)[0],lambda w:objective(w,X[:20],y[train][:20],2)[1],np.zeros(X.shape[1]))
assert err<1e-5
rows=[]; audit=None
for rate in [0,.05,.15]:
 for rep in range(20):
    rng=np.random.default_rng(100+rep); bad=np.zeros(len(train),bool); bad[rng.choice(len(train),round(rate*len(train)),replace=False)]=True
    yn=y[train].copy(); yn[bad]=1-yn[bad]
    for gamma in [0,2]:
        fit=minimize(objective,np.zeros(X.shape[1]),args=(X,yn,gamma),jac=True,method='L-BFGS-B',options={'maxiter':2000,'gtol':1e-8,'ftol':1e-12})
        assert fit.success, fit.message
        p=expit(Xt@fit.x)
        rows.append(dict(rate=rate,rep=rep,gamma=gamma,auroc=roc_auc_score(y[test],p),brier=brier_score_loss(y[test],p),accuracy=accuracy_score(y[test],p>=.5)))
        if rate==.15 and rep==0 and gamma==0:
            pt=expit((2*yn-1)*(X@fit.x)); logp=np.log(pt); bce=1-pt; focal=(1-pt)**2*(1-pt-2*pt*logp)
            audit=pd.DataFrame(dict(row_id=train,flipped=bad,pt=pt,bce_gradient=bce,focal_gradient=focal))
a=pd.DataFrame(rows); a.to_csv(ROOT/'examples/noise-experiments.csv',index=False); audit.to_csv(ROOT/'examples/gradient-audit.csv',index=False)
summary=a.groupby(['rate','gamma'])[['auroc','brier','accuracy']].mean().reset_index()
mass={c:float(audit.loc[audit.flipped,c].sum()/audit[c].sum()) for c in ['bce_gradient','focal_gradient']}
result={'n_train':len(train),'n_test':len(test),'fits':len(a),'gradient_check_error':err,'summary':summary.to_dict('records'),'flipped_fraction':float(audit.flipped.mean()),'flipped_logit_gradient_share':mass,'versions':{}}
import sklearn,scipy
result['versions']={'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'scikit-learn':sklearn.__version__}
(ROOT/'examples/analysis-results.json').write_text(json.dumps(result,indent=2))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white'})
colors={0:'#007f86',2:'#d2476d'}
fig,axes=plt.subplots(1,3,figsize=(12,3.8))
for ax,metric,label in zip(axes,['auroc','brier','accuracy'],['Test AUROC ↑','Test Brier score ↓','Test accuracy ↑']):
 for gamma in [0,2]:
    v=a[a.gamma==gamma].groupby('rate')[metric]; m=v.mean(); lo=v.quantile(.1); hi=v.quantile(.9)
    ax.plot(m.index*100,m.values,'o-',color=colors[gamma],label='BCE' if gamma==0 else 'Focal γ=2')
    ax.fill_between(m.index*100,lo.values,hi.values,color=colors[gamma],alpha=.12)
 ax.set(xlabel='Training labels flipped (%)',ylabel=label,xticks=[0,5,15]);ax.grid(alpha=.15)
axes[0].legend(frameon=False);fig.suptitle('Harder labels did not make focal loss better',fontweight='bold');fig.tight_layout()
for ext in ['png','svg']:fig.savefig(ROOT/f'figures/focal-noise.{ext}',dpi=180,bbox_inches='tight')
fig,axes=plt.subplots(1,2,figsize=(10,4))
for bad,c,label in [(False,'#007f86','Original label'),(True,'#d2476d','Flipped label')]:
 v=audit[audit.flipped==bad];axes[0].scatter(v.pt,v.focal_gradient/v.bce_gradient,s=16,alpha=.65,c=c,label=label)
axes[0].set(xlabel='Probability assigned to the training label',ylabel='|Focal logit gradient| / |BCE logit gradient|');axes[0].legend(frameon=False)
for col,label,c in [('bce_gradient','BCE','#007f86'),('focal_gradient','Focal γ=2','#d2476d')]:
 v=audit.sort_values(col,ascending=False); cum=v[col].cumsum()/v[col].sum();axes[1].plot(np.arange(1,len(v)+1)/len(v),cum,label=label,color=c)
axes[1].plot([0,1],[0,1],':',color='gray');axes[1].set(xlabel='Fraction of rows, largest gradients first',ylabel='Cumulative absolute logit gradient');axes[1].legend(frameon=False)
fig.suptitle('The same predictions, two different gradient budgets',fontweight='bold');fig.tight_layout()
for ext in ['png','svg']:fig.savefig(ROOT/f'figures/focal-gradients.{ext}',dpi=180,bbox_inches='tight')
print(json.dumps(result,indent=2))
