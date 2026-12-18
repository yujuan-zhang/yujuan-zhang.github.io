from common import *
import pandas as pd,itertools
root=setup(__file__);source=root/'examples/gb1.csv';d=pd.read_csv(source);assert len(d)==149361 and d.sequences.is_unique;fitness=d.set_index('sequences').fitness.to_dict();wt='VDGV';assert fitness[wt]==1
rows=[]
for seq,f in fitness.items():
 changed=[i for i in range(4) if seq[i]!=wt[i]]
 if len(changed)!=2:continue
 i,j=changed;a=list(wt);a[i]=seq[i];a=''.join(a);b=list(wt);b[j]=seq[j];b=''.join(b)
 if a not in fitness or b not in fitness:continue
 fa,fb=fitness[a],fitness[b];pred=fa+fb-1;epsilon=f-fa-fb+1
 rows.append(dict(sequence=seq,pos_i=[39,40,41,54][i],pos_j=[39,40,41,54][j],aa_i=seq[i],aa_j=seq[j],single_a=a,single_b=b,fitness=f,single_a_fitness=fa,single_b_fitness=fb,additive_prediction=pred,interaction=epsilon,log1p_interaction=np.log1p(f)-np.log1p(fa)-np.log1p(fb)+np.log(2),negative_to_positive_a=bool(fa<1 and f>fb),negative_to_positive_b=bool(fb<1 and f>fa)))
r=pd.DataFrame(rows);r.to_csv(root/'examples/double-mutants.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4.5));h=axs[0].hexbin(r.additive_prediction,r.fitness,gridsize=40,mincnt=1,cmap='magma');fig.colorbar(h,ax=axs[0],label='Double variants per hexagon');lims=[min(r.additive_prediction.min(),0),max(r.additive_prediction.max(),r.fitness.max())];axs[0].plot(lims,lims,':',c='gray');axs[0].set(xlabel='Prediction from two single effects\n(on the raw relative-fitness scale)',ylabel='Measured double-mutant fitness')
for pair,c in zip([(39,40),(39,41),(39,54),(40,41),(40,54),(41,54)],plt.cm.tab10.colors):
 t=r[(r.pos_i==pair[0])&(r.pos_j==pair[1])];v=np.sort(t.interaction);axs[1].step(v,np.arange(1,len(v)+1)/len(v),where='post',label=str(pair),c=c)
axs[1].axvline(0,c='gray',ls=':');axs[1].set(xlabel='Raw-scale interaction ε',ylabel='Fraction of measured double mutants');axs[1].legend(fontsize=7,frameon=False);save(fig,root,'epistasis-audit')
# Inspect one predeclared pair; do not select a pair because its heatmap is strongest.
pair=r[(r.pos_i==39)&(r.pos_j==54)];aas=list('ACDEFGHIKLMNPQRSTVWY');mat=pair.pivot(index='aa_i',columns='aa_j',values='interaction').reindex(index=aas,columns=aas)
fig,axs=plt.subplots(1,2,figsize=(11,4.5));bound=np.nanquantile(abs(mat.to_numpy()),.98);im=axs[0].imshow(mat,cmap='coolwarm',vmin=-bound,vmax=bound);fig.colorbar(im,ax=axs[0],label='Raw relative-fitness interaction');axs[0].set(xticks=range(20),yticks=range(20),xticklabels=aas,yticklabels=aas,xlabel='Residue at position 54',ylabel='Residue at position 39',title='GB1 positions 39 × 54')
# Pick the largest raw-scale rescue for inspection; explicitly post-hoc, no significance claim.
candidates=r[r.negative_to_positive_a&r.negative_to_positive_b];case=candidates.sort_values('interaction',ascending=False).iloc[0]
y=[1,case.single_a_fitness,case.single_b_fitness,case.fitness];axs[1].plot([0,1],[y[0],y[1]],'o-',c=COLORS[0]);axs[1].plot([0,1],[y[2],y[3]],'o-',c=COLORS[1]);axs[1].set(xticks=[0,1],xticklabels=['First mutation absent','First mutation present'],ylabel='Measured relative fitness',title=f'Post-hoc case: {case.sequence}');axs[1].text(.02,.97,f'Background: {wt} → {case.single_a}\nOther mutation: {case.single_b} → {case.sequence}',transform=axs[1].transAxes,va='top',fontsize=8);save(fig,root,'epistasis-background')
record(root,{'measured_rows':len(d),'complete_double_mutants':len(r),'median_abs_raw_interaction':float(abs(r.interaction).median()),'negative_additive_predictions':int((r.additive_prediction<0).sum()),'raw_spearman':float(r[['additive_prediction','fitness']].corr(method='spearman').iloc[0,1]),'sign_rescue_cases':len(candidates),'posthoc_case':case.to_dict(),'zero_fitness_rows':int((d.fitness==0).sum())},'Public measured GB1 deep-mutational-scan table; arithmetic reanalysis; not a fitted sequence model',[source])
