from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd,anndata as ad
from scipy import sparse
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler,normalize
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
name=sys.argv[1]; data=Path(sys.argv[2]); out=Path(__file__).resolve().parents[1] if Path(__file__).name=='analyze.py' else Path('/tmp')/name
(out/'examples').mkdir(parents=True,exist_ok=True);(out/'figures').mkdir(exist_ok=True)
assert hashlib.sha256(data.read_bytes()).hexdigest() == '0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38', 'Unexpected dataset artifact'
a=ad.read_h5ad(data); Z=a.obsm['X_pca'][:,:30].astype(np.float64); U=a.obsm['X_umap']; labels=np.asarray(a.obs['louvain'].astype(str)); n=len(a)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
 fig.tight_layout()
 for ext in ['png','svg']:fig.savefig(out/f'figures/{name}.{ext}',dpi=180,bbox_inches='tight')
def scatter(ax,v,title,cmap='viridis',vmax=None):
 im=ax.scatter(U[:,0],U[:,1],c=v,s=4,cmap=cmap,vmin=0,vmax=vmax,rasterized=True);ax.set(title=title,xticks=[],yticks=[]);return im
provenance={'source':'https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad','sha256':hashlib.sha256(data.read_bytes()).hexdigest(),'cells':n,'features':a.n_vars,'reference_groups':pd.Series(labels).value_counts().to_dict(),'run_date':'2026-12-18'}
(out/'examples/input-source.json').write_text(json.dumps(provenance,indent=2))
if 'gene-vocabulary' in name:
 X=pd.DataFrame(np.asarray(a.X),index=a.obs_names,columns=a.var_names)
 tr,te=train_test_split(np.arange(n),test_size=.4,stratify=labels,random_state=17)
 sc=StandardScaler().fit(X.iloc[tr]);model=LogisticRegression(C=.1,max_iter=2000).fit(sc.transform(X.iloc[tr]),labels[tr])
 incoming=X.iloc[te,np.random.default_rng(17).permutation(a.n_vars)]
 p=model.predict_proba(sc.transform(X.iloc[te])); wrong=model.predict_proba(sc.transform(incoming.to_numpy()))
 restored=model.predict_proba(sc.transform(incoming.reindex(columns=X.columns)))
 assert np.array_equal(p,restored)
 pred=model.classes_[p.argmax(1)];wp=model.classes_[wrong.argmax(1)];delta=np.max(abs(p-wrong),axis=1)
 result={'test_cells':len(te),'changed_prediction_fraction':float(np.mean(pred!=wp)),'reference_agreement_aligned':float(np.mean(pred==labels[te])),'reference_agreement_misordered':float(np.mean(wp==labels[te])),'max_restored_difference':float(abs(p-restored).max()),'mean_max_probability_difference':float(delta.mean())}
 pd.DataFrame({'cell':a.obs_names[te],'reference':labels[te],'aligned':pred,'misordered':wp,'max_probability_difference':delta}).to_csv(out/'examples/predictions.csv',index=False)
 pd.DataFrame({'position':np.arange(a.n_vars),'gene':a.var_names}).to_csv(out/'examples/feature-contract.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(12,5))
 for ax,pr,title in zip(axs,[pred,wp],['Genes aligned','Same shape, columns shuffled']):
  tab=pd.crosstab(pd.Categorical(labels[te],categories=model.classes_),pd.Categorical(pr,categories=model.classes_),dropna=False).to_numpy(); norm=tab/np.maximum(1,tab.sum(1,keepdims=True))
  ax.imshow(norm,vmin=0,vmax=1,cmap='YlGnBu');ax.set(xticks=range(8),yticks=range(8),xticklabels=model.classes_,yticklabels=model.classes_,title=title,ylabel='Archived annotation',xlabel='Prediction');ax.tick_params(axis='x',rotation=80)
  for i in range(8):
   for j in range(8):ax.text(j,i,str(tab[i,j]),ha='center',va='center',fontsize=7,color='white' if norm[i,j]>.5 else '#333333')
 save(fig,'alignment-confusion')
 fig,axs=plt.subplots(1,2,figsize=(10,4));scatter(axs[0],np.zeros(n),'Technical test cells: changed class');axs[0].scatter(U[te,0],U[te,1],c=(pred!=wp),s=7,cmap='coolwarm',vmin=0,vmax=1)
 axs[1].plot(np.sort(delta),np.arange(1,len(te)+1)/len(te),color='#d2476d');axs[1].set(xlabel='Largest class-probability change per cell',ylabel='Cumulative fraction of test cells');save(fig,'alignment-recovery')
elif 'graph-smoothing' in name:
 nn=NearestNeighbors(n_neighbors=21).fit(Z).kneighbors(Z,return_distance=False)
 nn=np.array([row[row!=i][:20] for i,row in enumerate(nn)])
 A=sparse.csr_matrix((np.ones(n*20),(np.repeat(np.arange(n),20),nn.ravel())),shape=(n,n));A=A.maximum(A.T)
 P=.5*sparse.eye(n)+.5*sparse.diags(1/np.asarray(A.sum(1)).ravel())@A
 genes=['PPBP','MS4A1','NKG7'];groups=['Megakaryocytes','B cells','NK cells']; raw=a.raw[:,genes].X;start=raw.toarray() if sparse.issparse(raw) else np.asarray(raw);v=start.copy();values={0:v.copy()}; rows=[]
 for step in range(21):
  if step>0:v=P@v
  if step in [0,1,5,20]:values[step]=v.copy()
  for j,(gene,group) in enumerate(zip(genes,groups)):
   inside=labels==group
   rows.append(dict(step=step,gene=gene,inside_n=int(inside.sum()),contrast=float(v[inside,j].mean()-v[~inside,j].mean()),variance=float(v[:,j].var()),new_gt_1e6=int(((start[:,j]==0)&(~inside)&(v[:,j]>1e-6)).sum()),new_gt_01=int(((start[:,j]==0)&(~inside)&(v[:,j]>.1)).sum())))
 tab=pd.DataFrame(rows);tab.to_csv(out/'examples/smoothing-metrics.csv',index=False);result={'metrics':rows}
 fig,axs=plt.subplots(3,4,figsize=(12,8))
 for j,gene in enumerate(genes):
  vmax=max(1,np.quantile(start[:,j],.995))
  for col,step in enumerate([0,1,5,20]):im=scatter(axs[j,col],values[step][:,j],f'{gene} · step {step}','magma',vmax)
  fig.colorbar(im,ax=axs[j,:].tolist(),fraction=.015,pad=.01)
 fig.subplots_adjust(right=.86,wspace=.08,hspace=.2)
 for ext in ['png','svg']:fig.savefig(out/f'figures/marker-diffusion.{ext}',dpi=180,bbox_inches='tight')
 fig,axs=plt.subplots(1,3,figsize=(12,3.8))
 for gene,c in zip(genes,['#d2476d','#007f86','#8654ba']):
  t=tab[tab.gene==gene];axs[0].plot(t.step,t.contrast/t.contrast.iloc[0],label=gene,c=c);axs[1].plot(t.step,t.new_gt_1e6,c=c);axs[2].plot(t.step,t.variance/t.variance.iloc[0],c=c)
 for ax,title in zip(axs,['Within–outside contrast / initial','New nonzero values outside group (>10⁻⁶)','Variance / initial']):ax.set(xlabel='Diffusion steps',title=title)
 axs[0].legend(frameon=False);save(fig,'smoothing-diagnostics')
 pd.DataFrame({f'{g}_step{s}':v[:,j] for s,v in values.items() for j,g in enumerate(genes)},index=a.obs_names).to_csv(out/'examples/cell-values.csv')
else:
 def neighbors(z,metric,k=20):
  ids=NearestNeighbors(n_neighbors=k+1,metric=metric).fit(z).kneighbors(z,return_distance=False);return np.array([r[r!=i][:k] for i,r in enumerate(ids)])
 def jac(x,y):return np.array([len(set(p)&set(q))/len(set(p)|set(q)) for p,q in zip(x,y)])
 e=neighbors(Z,'euclidean');c=neighbors(Z,'cosine');j=jac(e,c); ne=normalize(Z);assert np.array_equal(neighbors(ne,'euclidean'),c)
 rng=np.random.default_rng(17);radial=Z.copy();radial[rng.choice(n,round(.2*n),replace=False)]*=3
 er=jac(e,neighbors(radial,'euclidean'));cr=jac(c,neighbors(radial,'cosine'));assert np.all(cr==1)
 ea=(labels[e]==labels[:,None]).mean(1);ca=(labels[c]==labels[:,None]).mean(1);q=int(np.argmin(j))
 result={'median_jaccard':float(np.median(j)),'fraction_jaccard_below_half':float(np.mean(j<.5)),'mean_same_annotation_euclidean':float(ea.mean()),'mean_same_annotation_cosine':float(ca.mean()),'radial_euclidean_median_jaccard':float(np.median(er)),'radial_cosine_all_unchanged':True,'query':str(a.obs_names[q]),'query_jaccard':float(j[q]),'k_sensitivity':{str(k):float(np.median(jac(neighbors(Z,'euclidean',k),neighbors(Z,'cosine',k)))) for k in [10,20,40]}}
 pd.DataFrame({'cell':a.obs_names,'jaccard':j,'pc_norm':np.linalg.norm(Z,axis=1),'same_annotation_euclidean':ea,'same_annotation_cosine':ca,'radial_euclidean_jaccard':er}).to_csv(out/'examples/neighborhood-audit.csv',index=False)
 pd.DataFrame({'rank':np.arange(1,21),'euclidean':a.obs_names[e[q]],'cosine':a.obs_names[c[q]]}).to_csv(out/'examples/query-neighbors.csv',index=False)
 fig,axs=plt.subplots(1,3,figsize=(12,3.8));im=scatter(axs[0],j,'Neighbor-set agreement');fig.colorbar(im,ax=axs[0],label='Jaccard');axs[1].scatter(np.linalg.norm(Z,axis=1),j,s=5,alpha=.4,color='#007f86');axs[1].set(xlabel='Length of the 30-PC vector',ylabel='Jaccard');axs[2].scatter(ea,ca,s=7,alpha=.2,color='#d2476d');axs[2].plot([0,1],[0,1],':',c='gray');axs[2].set(xlabel='Same annotation: Euclidean',ylabel='Same annotation: cosine');save(fig,'distance-audit')
 fig,axs=plt.subplots(1,3,figsize=(12,3.8))
 for ax,ids,title in zip(axs[:2],[e[q],c[q]],['Euclidean neighbors','Cosine neighbors']):
  ax.scatter(U[:,0],U[:,1],s=3,c='#ddd');ax.scatter(U[ids,0],U[ids,1],s=18,c='#d2476d');ax.scatter(*U[q],s=85,marker='*',c='#007f86');ax.set(title=title,xticks=[],yticks=[])
 for vals,label,col in [(er,'Euclidean','#d2476d'),(cr,'Cosine','#007f86')]:axs[2].plot(np.sort(vals),np.arange(1,n+1)/n,label=label,c=col)
 axs[2].legend(frameon=False);axs[2].set(xlabel='Jaccard before/after radial scaling',ylabel='Cumulative fraction');save(fig,'neighbors-case-study')
(out/'examples/analysis-results.json').write_text(json.dumps(result,indent=2));print(name,json.dumps(result)[:1600])
