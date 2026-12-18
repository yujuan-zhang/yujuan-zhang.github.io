from common import *
import pandas as pd
from scipy.special import expit,logit
from sklearn.metrics import log_loss,brier_score_loss
root=setup(__file__);source=root/'examples/gb1-screen-scores.csv';d=pd.read_csv(source);y=d.label.to_numpy();p=np.clip(d.score.to_numpy(),1e-6,1-1e-6)
def weights(prior,hard=False):
 w=np.ones(len(y))
 if hard:w=np.where(y==1,np.where(p<.5,8.,1.),np.where(p>.5,8.,1.))
 w[y==1]*=prior/w[y==1].sum();w[y==0]*=(1-prior)/w[y==0].sum();return w
rows=[];bins=[]
for prior in [.005,.01,.025,.05,.1,.2,.5]:
 q=expit(logit(p)+logit(prior))
 for shift in ['prior_only','hard_conditional_selection']:
  w=weights(prior,shift!='prior_only')
  for kind,scores in [('source_score',p),('prior_corrected',q)]:
   rows.append(dict(prior=prior,shift=shift,method=kind,nll=log_loss(y,scores,sample_weight=w),brier=brier_score_loss(y,scores,sample_weight=w),mean_score=float(w@scores)))
   if prior==.01:
    for b in range(10):
     idx=(scores>=b/10)&(scores<((b+1)/10 if b<9 else 1.00001))
     if w[idx].sum()>0:bins.append(dict(shift=shift,method=kind,bin=b,mass=float(w[idx].sum()),mean_score=float(np.average(scores[idx],weights=w[idx])),observed_fraction=float(np.average(y[idx],weights=w[idx]))))
r=pd.DataFrame(rows);r.to_csv(root/'examples/prior-audit.csv',index=False);pd.DataFrame(bins).to_csv(root/'examples/reliability.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4))
for ax,shift in zip(axs,['prior_only','hard_conditional_selection']):
 for kind,c in [('source_score',COLORS[1]),('prior_corrected',COLORS[0])]:
  t=r[(r['shift']==shift)&(r.method==kind)];ax.plot(t.prior,t.nll,'o-',label=kind,c=c)
 ax.set(xscale='log',xlabel='Constructed target prior',ylabel='Weighted log loss',title=shift.replace('_',' '));ax.legend(frameon=False,fontsize=8)
save(fig,root,'prior-loss')
fig,axs=plt.subplots(1,2,figsize=(11,4));b=pd.DataFrame(bins)
for ax,shift in zip(axs,['prior_only','hard_conditional_selection']):
 for kind,c in [('source_score',COLORS[1]),('prior_corrected',COLORS[0])]:
  t=b[(b['shift']==shift)&(b.method==kind)];ax.scatter(t.mean_score,t.observed_fraction,s=20+200*t.mass,c=c,label=kind);ax.plot(t.mean_score,t.observed_fraction,c=c,alpha=.4)
 ax.plot([0,1],[0,1],':',c='gray');ax.set(xlabel='Weighted mean score',ylabel='Weighted observed hit fraction',title='Target prior 1%: '+shift.replace('_',' '));ax.legend(fontsize=7,frameon=False)
save(fig,root,'prior-calibration')
record(root,{'source_prior':.5,'target_prevalence_constructed_not_estimated':True,'summary_at_1_percent':r[r.prior==.01].to_dict('records'),'all_metrics':rows},'Real GB1 labels and fitted source scores; explicitly constructed weighted target populations; no prospective deployment evidence',[source])
