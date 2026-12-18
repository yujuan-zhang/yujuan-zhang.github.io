from common import *
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from scipy.stats import spearmanr
root=setup(__file__);source=root/'examples/gb1.csv';d=pd.read_csv(source);aa='ACDEFGHIKLMNPQRSTVWY';X=np.array([[aa.index(a) for a in s] for s in d.sequences]);y=np.log1p(d.fitness.to_numpy());rng=np.random.default_rng(17);source_ids=rng.permutation(np.flatnonzero(d.sequences.str[3].eq('V')));tr=source_ids[:4500];iid=source_ids[4500:6500];shift=rng.choice(np.flatnonzero(d.sequences.str[3].eq('A')),size=2000,replace=False);te=np.r_[iid,shift];pred=[]
for seed in range(8):
 boot=np.random.default_rng(100+seed).choice(tr,size=len(tr),replace=True);m=HistGradientBoostingRegressor(categorical_features=[0,1,2,3],max_iter=100,max_leaf_nodes=15,l2_regularization=1,random_state=seed).fit(X[boot],y[boot]);prediction=m.predict(X[te]);control=X[te].copy();control[:,3]=aa.index('V');assert np.array_equal(prediction,m.predict(control));pred.append(prediction)
p=np.stack(pred);mean=p.mean(0);std=p.std(0);error=abs(mean-y[te]);r=pd.DataFrame({'sequence':d.sequences.iloc[te].to_numpy(),'group':np.repeat(['position54=V holdout','position54=A shift'],[len(iid),len(shift)]),'observed_log1p':y[te],'mean':mean,'between_model_sd':std,'absolute_error':error});r.to_csv(root/'examples/ensemble-predictions.csv',index=False);pd.DataFrame(p.T).to_csv(root/'examples/member-predictions.csv',index=False)
rows=[]
for group,t in r.groupby('group'):rows.append({'group':group,'n':len(t),'mae':float(t.absolute_error.mean()),'mean_member_sd':float(t.between_model_sd.mean()),'sd_error_spearman':float(t.between_model_sd.corr(t.absolute_error,method='spearman'))})
fig,axs=plt.subplots(1,2,figsize=(11,4))
for group,c in zip(r.group.unique(),COLORS):
 t=r[r.group==group];axs[0].scatter(t.between_model_sd,t.absolute_error,s=6,c=c,alpha=.35,label=group);order=np.argsort(t.between_model_sd);v=t.absolute_error.to_numpy()[order];axs[1].plot(np.arange(1,len(v)+1)/len(v),np.cumsum(v)/np.arange(1,len(v)+1),c=c,label=group)
axs[0].set(xlabel='Between-model standard deviation',ylabel='Absolute error on log1p scale');axs[0].legend(frameon=False,fontsize=7);axs[1].set(xlabel='Fraction retained, lowest disagreement first',ylabel='Mean absolute error among retained');axs[1].legend(frameon=False,fontsize=7);save(fig,root,'ensemble-audit')
# Inspect the largest error among the bottom quartile of disagreement in the shifted group.
ix=np.arange(len(iid),len(te));eligible=ix[std[ix]<=np.quantile(std[ix],.25)];q=eligible[np.argmax(error[eligible])];fig,axs=plt.subplots(1,2,figsize=(11,3.5));axs[0].scatter(np.arange(1,9),p[:,q],c=COLORS[0]);axs[0].axhline(y[te[q]],c=COLORS[1],ls='--',label='Measured log1p fitness');axs[0].set(xlabel='Bootstrap model',ylabel='Prediction',title='Post-hoc low-disagreement error: '+str(r.iloc[q].sequence));axs[0].legend(fontsize=8,frameon=False)
for group,c in zip(r.group.unique(),COLORS):
 t=np.sort(r[r.group==group].between_model_sd);axs[1].step(t,np.arange(1,len(t)+1)/len(t),where='post',c=c,label=group)
axs[1].set(xlabel='Between-model standard deviation',ylabel='Cumulative fraction');axs[1].legend(frameon=False,fontsize=7);save(fig,root,'ensemble-case')
record(root,{'train_unique_variants':len(tr),'members':8,'summary':rows,'posthoc_case':r.iloc[q].to_dict(),'case_member_predictions':p[:,q].tolist()},'Measured GB1 fitness; bootstrap gradient-boosted regressors, not deep/Bayesian ensembles; residue-specific constructed input shift',[source])
