from common import *
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage,leaves_list
from scipy.spatial.distance import squareform
import pandas as pd
root=setup(__file__);source=root/'examples/hbb.fasta';records=list(SeqIO.parse(source,'fasta'))
# Keep full-length beta-globin-sized records and standard amino acids only.
standard=set('ACDEFGHIKLMNPQRSTVWY');records=[r for r in records if 130<=len(r.seq)<=170 and set(str(r.seq))<=standard];n=len(records)
aligner=Align.PairwiseAligner(mode='global');aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-10;aligner.extend_gap_score=-.5
identity=np.eye(n);coverage=np.eye(n)
for i in range(n):
 for j in range(i):
  a=aligner.align(str(records[i].seq),str(records[j].seq))[0];coords=a.indices;paired=(coords[0]>=0)&(coords[1]>=0);ix=coords[:,paired]
  matches=sum(records[i].seq[x]==records[j].seq[y] for x,y in zip(*ix))
  identity[i,j]=identity[j,i]=matches/max(len(records[i].seq),len(records[j].seq));coverage[i,j]=coverage[j,i]=paired.sum()/max(len(records[i].seq),len(records[j].seq))
rng=np.random.default_rng(17);random_test=np.sort(rng.choice(n,round(.25*n),replace=False));rows=[];summaries=[]
for cutoff in [.7,.8,.9,.95]:
 adj=(identity>=cutoff)&(coverage>=.9);count,groups=connected_components(adj,directed=False)
 group_ids=np.unique(groups);rng=np.random.default_rng(17);rng.shuffle(group_ids);testgroups=[];size=0
 for g in group_ids:
  if size>=round(.25*n):break
  testgroups.append(g);size+=sum(groups==g)
 grouped_test=np.flatnonzero(np.isin(groups,testgroups))
 for kind,te in [('random',random_test),('components',grouped_test)]:
  tr=np.setdiff1d(np.arange(n),te)
  if not len(tr):summaries.append(dict(cutoff=cutoff,split=kind,components=count,n_test=len(te),n_train=0,median_closest=None,fraction_at_cutoff=None));continue
  closest=identity[np.ix_(te,tr)].max(axis=1);summaries.append(dict(cutoff=cutoff,split=kind,components=count,n_test=len(te),n_train=len(tr),median_closest=float(np.median(closest)),fraction_at_cutoff=float(np.mean(closest>=cutoff))))
  for idx,best in zip(te,closest):rows.append(dict(cutoff=cutoff,split=kind,accession=records[idx].id,closest_training_identity=best))
  if cutoff==.8 and kind=='components':assert not np.any(adj[np.ix_(te,tr)])
pd.DataFrame(rows).to_csv(root/'examples/test-neighbors.csv',index=False);pd.DataFrame(summaries).to_csv(root/'examples/split-summary.csv',index=False)
pd.DataFrame(identity,index=[r.id for r in records],columns=[r.id for r in records]).to_csv(root/'examples/pairwise-identity.csv')
order=leaves_list(linkage(squareform(1-identity,checks=False),method='average'))
fig,axs=plt.subplots(1,2,figsize=(11,4.5));im=axs[0].imshow(identity[np.ix_(order,order)],cmap='magma',vmin=0,vmax=1);fig.colorbar(im,ax=axs[0],label='Matches / longer full sequence');axs[0].set(title=f'{n} reviewed beta-globin-sized records',xlabel='Sequence (clustered order)',ylabel='Sequence (clustered order)')
t=pd.DataFrame(rows)
for k,c in [('random',COLORS[1]),('components',COLORS[0])]:
 v=np.sort(t[(t.cutoff==.8)&(t.split==k)].closest_training_identity);axs[1].step(v,np.arange(1,len(v)+1)/len(v),where='post',label=k,color=c)
axs[1].axvline(.8,ls=':',c='gray');axs[1].set(xlabel='Closest training-sequence identity',ylabel='Fraction of test sequences',title='80% identity + 90% coverage components');axs[1].legend(frameon=False);save(fig,root,'protein-audit')
fig,axs=plt.subplots(1,2,figsize=(10,3.5));sizes=[]
for cutoff in [.7,.8,.9,.95]:
 count,g=connected_components((identity>=cutoff)&(coverage>=.9),directed=False);sz=np.bincount(g);sizes.append([cutoff,count,sz.max(),len(sz[sz==1])])
sizes=np.array(sizes);axs[0].plot(sizes[:,0],sizes[:,1],'o-',c=COLORS[0],label='Components');axs[0].plot(sizes[:,0],sizes[:,2],'o-',c=COLORS[1],label='Largest component');axs[0].set(xlabel='Identity edge threshold',ylabel='Number of sequences / components');axs[0].legend(frameon=False)
chosen=np.argsort(identity[random_test[0]])[-8:];q=random_test[0]
for pos,j in enumerate(chosen):axs[1].plot([0,identity[q,j]],[pos,pos],c=COLORS[0]);axs[1].scatter(identity[q,j],pos,c=COLORS[1])
axs[1].set(yticks=range(len(chosen)),yticklabels=[records[j].id.split('|')[1] for j in chosen],xlabel='Global sequence identity',title=f'Nearest relatives of {records[q].id.split("|")[1]} (includes self)');save(fig,root,'protein-components')
record(root,{'downloaded_records':len(list(SeqIO.parse(source,'fasta'))),'retained_records':n,'summaries':summaries},'Real UniProt sequence snapshot; computational splits; no trained classifier',[source])
