from common import *
import pandas as pd
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score,roc_auc_score,brier_score_loss
from matplotlib.colors import ListedColormap
root=setup(__file__);source=root/'examples/tox21.csv.gz';d=pd.read_csv(source);tasks=list(d.columns[:12]);RDLogger.DisableLog('rdApp.*');descriptors=[Descriptors.MolWt,Descriptors.MolLogP,Descriptors.TPSA,Descriptors.NumHDonors,Descriptors.NumHAcceptors,Descriptors.NumRotatableBonds,Descriptors.RingCount,Descriptors.FractionCSP3];features=[];keep=[];canonical=[]
for i,smi in enumerate(d.smiles):
 m=Chem.MolFromSmiles(smi)
 if m is not None:
  row=[f(m) for f in descriptors]
  if np.isfinite(row).all():features.append(row);keep.append(i);canonical.append(Chem.MolToSmiles(m))
d=d.iloc[keep].reset_index(drop=True);X=np.array(features);tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.3,random_state=17).split(X,groups=canonical));assert not (set(np.array(canonical)[tr])&set(np.array(canonical)[te]));sc=StandardScaler().fit(X[tr]);X=sc.transform(X);rows=[];preds=[]
for task in tasks:
 y=d[task].to_numpy();obs=np.isfinite(y[tr]);valid=te[np.isfinite(y[te])]
 for kind in ['observed_only','missing_as_negative']:
  idx=tr[obs] if kind=='observed_only' else tr;targets=y[idx] if kind=='observed_only' else np.nan_to_num(y[idx],nan=0)
  model=LogisticRegression(C=1,max_iter=2000).fit(X[idx],targets);p=model.predict_proba(X[valid])[:,1];rows.append(dict(task=task,method=kind,n_train=len(idx),missing_fraction=float(1-obs.mean()),n_test=len(valid),positive_test=int(y[valid].sum()),average_precision=average_precision_score(y[valid],p),auroc=roc_auc_score(y[valid],p),brier=brier_score_loss(y[valid],p),mean_predicted_probability=float(p.mean())))
  for i,v in zip(valid,p):preds.append(dict(row_id=int(keep[i]),task=task,method=kind,label=int(y[i]),probability=v))
r=pd.DataFrame(rows);r.to_csv(root/'examples/task-metrics.csv',index=False);pd.DataFrame(preds).to_csv(root/'examples/test-predictions.csv',index=False);pd.DataFrame({'source_row':keep,'split':np.where(np.isin(np.arange(len(d)),tr),'train','test')}).to_csv(root/'examples/split.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(12,4.5));display=d[tasks].iloc[:200].to_numpy();im=axs[0].imshow(np.where(np.isnan(display),-1,display),aspect='auto',cmap=ListedColormap(['#dddddd','#377d87','#d54371']),interpolation='nearest',vmin=-1,vmax=1);axs[0].set(xticks=range(12),xticklabels=tasks,ylabel='First 200 parsed molecules',title='Gray=missing · teal=0 · pink=1');axs[0].tick_params(axis='x',rotation=75)
a=r[r.method=='observed_only'].set_index('task');b=r[r.method=='missing_as_negative'].set_index('task');points=axs[1].scatter(a.mean_predicted_probability,b.mean_predicted_probability,c=a.missing_fraction,cmap='magma',s=45);fig.colorbar(points,ax=axs[1],label='Training missing fraction')
for task in ['NR-AhR','NR-Aromatase','NR-ER','SR-MMP']:axs[1].annotate(task,(a.loc[task,'mean_predicted_probability'],b.loc[task,'mean_predicted_probability']),fontsize=7)
axs[1].plot([0,.2],[0,.2],':',c='gray');axs[1].set(xlabel='Mean test probability: observed labels only',ylabel='Mean test probability: missing filled with 0');save(fig,root,'missing-label-audit')
fig,axs=plt.subplots(1,2,figsize=(11,4))
for ax,metric,label in [(axs[0],'average_precision','Average precision'),(axs[1],'brier','Brier score (lower is better)')]:
 for task in tasks:ax.plot([0,1],[a.loc[task,metric],b.loc[task,metric]],'o-',lw=1,label=task)
 ax.set(xticks=[0,1],xticklabels=['Observed only','Missing = negative'],ylabel=label)
axs[1].legend(fontsize=7,bbox_to_anchor=(1.03,1));save(fig,root,'missing-label-metrics')
record(root,{'source_rows':len(pd.read_csv(source)),'parsed_molecules':len(d),'unique_canonical_smiles':len(set(canonical)),'tasks':tasks,'n_train_molecules':len(tr),'n_test_molecules':len(te),'missing_fraction_all':float(d[tasks].isna().to_numpy().mean()),'metrics':rows},'Real public Tox21 labels and SMILES; eight-descriptor logistic fits; canonical-SMILES grouped random split, not scaffold generalization',[source])
