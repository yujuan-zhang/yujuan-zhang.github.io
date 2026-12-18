from common import *
import pandas as pd,math
from fractions import Fraction
from scipy.stats import norm
root=setup(__file__);source=root/'examples/gb1-regression-scores.csv';d=pd.read_csv(source);d['group']=np.where(d.distance<=1,'distance 0–1','distance '+d.distance.astype(str));d['residual']=abs(d.observed_log1p-d.prediction);ca=d[d.split=='calibration'];te=d[d.split=='test'];groups=['distance 0–1','distance 2','distance 3','distance 4']
def threshold(v):
 n=len(v);k=math.ceil(Fraction(9,10)*(n+1));return np.sort(v)[k-1] if k<=n else np.inf
q=threshold(ca.residual.to_numpy());rows=[];groupq={}
for group in groups:
 cal=ca[ca.group==group];test=te[te.group==group];gq=threshold(cal.residual.to_numpy());groupq[group]=gq
 for kind,t in [('pooled',q),('groupwise',gq)]:
  hits=int((test.residual<=t).sum());n=len(test);p=hits/n if n else np.nan;z=norm.ppf(.975);center=(p+z*z/(2*n))/(1+z*z/n) if n else np.nan;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n) if n else np.nan
  rows.append(dict(group=group,method=kind,n_calibration=len(cal),n_test=n,threshold=t,coverage=p,covered=hits,wilson_low=center-half,wilson_high=center+half))
r=pd.DataFrame(rows);r.to_csv(root/'examples/group-coverage.csv',index=False);d.to_csv(root/'examples/residuals.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(12,4))
for kind,offset,c in [('pooled',-.08,COLORS[1]),('groupwise',.08,COLORS[0])]:
 t=r[r.method==kind];axs[0].errorbar(np.arange(4)+offset,t.coverage,yerr=[t.coverage-t.wilson_low,t.wilson_high-t.coverage],fmt='o',c=c,label=kind,capsize=3)
axs[0].axhline(.9,c='gray',ls=':');axs[0].set(xticks=range(4),xticklabels=groups,ylim=(0,1.06),ylabel='Observed holdout coverage');axs[0].tick_params(axis='x',rotation=20);axs[0].legend(frameon=False)
for group,c in zip(groups,COLORS):
 t=np.sort(ca[ca.group==group].residual);axs[1].step(t,np.arange(1,len(t)+1)/len(t),where='post',c=c,label=f'{group}: n={len(t)}')
axs[1].axvline(q,c='black',ls=':',label='Pooled threshold');axs[1].set(xlabel='Calibration absolute residual: log1p fitness',ylabel='Cumulative fraction');axs[1].legend(fontsize=7,frameon=False);save(fig,root,'subgroup-coverage')
fig,ax=plt.subplots(figsize=(10,3));display=[]
for group in groups:
 row=r[(r.group==group)&(r.method=='groupwise')].iloc[0];display.append([group,str(row.n_calibration),str(row.n_test),f'{q:.4f}','∞' if np.isinf(row.threshold) else f'{row.threshold:.4f}',f'{row.coverage:.1%}'])
ax.axis('off');table=ax.table(cellText=display,colLabels=['Input group','Calibration n','Test n','Pooled half-width','Group half-width','Group coverage'],loc='center',cellLoc='center');table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.7);save(fig,root,'subgroup-support')
record(root,{'pooled_half_width':q,'overall_pooled_coverage':float((te.residual<=q).mean()),'overall_groupwise_coverage':float(np.mean([v<=groupq[g] for v,g in zip(te.residual,te.group)])),'summary':[{k:('infinity' if isinstance(v,float) and np.isinf(v) else v) for k,v in row.items()} for row in rows]},'Real measured GB1 outcomes; fixed random within-library regression split; groups defined by input Hamming distance, not outcomes',[source])
