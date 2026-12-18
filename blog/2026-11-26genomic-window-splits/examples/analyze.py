from common import *
import pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy import sparse
from matplotlib.ticker import FuncFormatter
root=setup(__file__);source=root/'examples/cpgIslandExt.txt.gz';raw=pd.read_csv(source,sep='\t',header=None);d=raw.loc[raw[1].eq('chr22'),[1,2,3]].copy();d.columns=['chrom','start','end'];d=d.sort_values('start').reset_index(drop=True)
# Select a deterministic non-overlapping subset in chromosome order.
keep=[];last=-1
for i,r in d.iterrows():
 if r.start>=last:keep.append(i);last=r.end
d=d.loc[keep].reset_index(drop=True);center=((d.start+d.end)//2).to_numpy();n=len(d)
def overlap_matrix(start,end):return np.maximum(0,np.minimum(end[:,None],end[None,:])-np.maximum(start[:,None],start[None,:]))
orig=overlap_matrix(d.start.to_numpy(),d.end.to_numpy());assert not orig[np.triu_indices(n,1)].any()
rng=np.random.default_rng(17);test=np.sort(rng.choice(n,round(n*.3),replace=False));train=np.setdiff1d(np.arange(n),test);summaries=[];plotdata={}
for width in [512,1024,2114,4096,8192]:
 start=np.maximum(0,center-width//2);end=start+width;ov=overlap_matrix(start,end);adj=ov>0;np.fill_diagonal(adj,False);cnt,groups=connected_components(sparse.csr_matrix(adj),directed=False)
 gids=np.unique(groups);np.random.default_rng(17).shuffle(gids);chosen=[];total=0
 for g in gids:
  if total>=round(.3*n):break
  chosen.append(g);total+=sum(groups==g)
 gt=np.flatnonzero(np.isin(groups,chosen));gr=np.setdiff1d(np.arange(n),gt);assert not ov[np.ix_(gt,gr)].any()
 cross=ov[np.ix_(test,train)];fraction=(cross>0).any(1).mean();maxfrac=cross.max(1)/width
 summaries.append(dict(width=width,n_regions=n,n_test=len(test),test_with_train_overlap=float(fraction),cross_pairs=int((cross>0).sum()),median_max_shared_fraction=float(np.median(maxfrac)),components=cnt,grouped_test=len(gt),largest_component=int(np.bincount(groups).max())))
 plotdata[width]=(start,end,ov,groups,maxfrac)
 if width==2114:
  d['window_start']=start;d['window_end']=end;d['random_split']=np.where(np.isin(np.arange(n),test),'test','train');d['component']=groups;d['grouped_split']=np.where(np.isin(np.arange(n),gt),'test','train');d.to_csv(root/'examples/regions-and-splits.csv',index=False)
pd.DataFrame(summaries).to_csv(root/'examples/window-audit.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4));t=pd.DataFrame(summaries);axs[0].plot(t.width,t.test_with_train_overlap,'o-',c=COLORS[1]);axs[0].set(xlabel='Centered input length (bp)',ylabel='Fraction of random test windows\noverlapping training input',ylim=(0,1))
for width,c in zip([1024,2114,4096],COLORS):
 v=np.sort(plotdata[width][4]);axs[1].step(v,np.arange(1,len(v)+1)/len(v),where='post',label=str(width)+' bp',c=c)
axs[1].set(xlabel='Largest shared fraction with one train window',ylabel='Fraction of random test windows');axs[1].legend(frameon=False);save(fig,root,'window-audit')
start,end,ov,groups,_=plotdata[2114];cross=ov[np.ix_(test,train)];a,b=np.unravel_index(cross.argmax(),cross.shape);i,j=test[a],train[b];region=np.flatnonzero((end>min(start[i],start[j])-300)&(start<max(end[i],end[j])+300))
fig,axs=plt.subplots(2,1,figsize=(11,5),sharex=True)
for y,idx in enumerate(region):
 c=COLORS[1] if idx in test else COLORS[0];axs[0].plot([d.start[idx],d.end[idx]],[y,y],lw=6,c=c);axs[1].plot([start[idx],end[idx]],[y,y],lw=6,c=c)
axs[0].set(title='Actual non-overlapping CpG islands · teal=train, pink=test',yticks=[]);axs[1].set(title='The same centers after expansion to 2,114 bp',xlabel='hg38 chr22 coordinate (Mb)',yticks=[]);axs[1].xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1e6:.4f}'));save(fig,root,'window-locus')
record(root,{'chromosome':'chr22','selected_regions':n,'summary':summaries,'illustrated_pair':{'test_row':int(i),'train_row':int(j),'shared_bp':int(ov[i,j])}},'Real UCSC CpG-island annotation; constructed centered model windows; no ATAC reads or predictor',[source])
