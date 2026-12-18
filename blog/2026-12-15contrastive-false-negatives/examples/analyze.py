from common import *
import sys,anndata as ad,pandas as pd,torch
from torch import nn
import torch.nn.functional as F
root=setup(__file__);source=Path(sys.argv[1]);assert hashlib.sha256(source.read_bytes()).hexdigest()=='0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38', 'Unexpected processed PBMC artifact';a=ad.read_h5ad(source);rng=np.random.default_rng(17);ix=rng.choice(len(a),128,replace=False);Z=a.obsm['X_pca'][ix,:30].astype(float);Z/=np.linalg.norm(Z,axis=1,keepdims=True);labels=np.asarray(a.obs['louvain'].astype(str))[ix];v1=Z+rng.normal(0,.08,Z.shape);v2=Z+rng.normal(0,.08,Z.shape);torch.set_default_dtype(torch.float64);torch.set_num_threads(1);X=torch.tensor(np.r_[v1,v2].tolist());n=128;N=256;pair=(torch.arange(N)+n)%N;same=torch.tensor((np.tile(labels,2)[:,None]==np.tile(labels,2)[None,:]).tolist());notself=~torch.eye(N,dtype=torch.bool);multipos=same&notself;rows=[];maps={};mass=[]
for kind in ['one_positive','annotation_oracle']:
 torch.manual_seed(17);model=nn.Linear(30,12,bias=False);opt=torch.optim.Adam(model.parameters(),lr=.01)
 for step in range(250):
  z=F.normalize(model(X),dim=1);logits=(z@z.T)/.2;logits=logits.masked_fill(~notself,-1e9);logp=F.log_softmax(logits,dim=1)
  if kind=='one_positive':loss=-logp[torch.arange(N),pair].mean()
  else:loss=-(logp*multipos).sum(1).div(multipos.sum(1)).mean()
  if step==0:
   prob=logp.exp();neg=notself.clone();neg[torch.arange(N),pair]=False;same_negative=same&neg;share=(prob*same_negative).sum(1)/(prob*neg).sum(1)
   if kind=='one_positive':mass=[dict(cell=str(a.obs_names[ix[i]]),annotation=str(labels[i]),same_annotation_negative_mass=float(share[i]),same_annotation_negative_count=int(same_negative[i].sum())) for i in range(n)]
  opt.zero_grad();loss.backward();opt.step()
 with torch.no_grad():
  z=F.normalize(model(X),dim=1);sim=z@z.T;sim.fill_diagonal_(-2);near=sim[:n,:n].topk(10,dim=1).indices;purity=float((torch.tensor((labels[:,None]==labels[None,:]).tolist()).gather(1,near)).double().mean());retrieval=float((sim[:n,n:].argmax(1)==torch.arange(n)).double().mean());sing=torch.linalg.svdvals(z-z.mean(0));p=sing.square()/sing.square().sum();rank=float(torch.exp(-(p*p.log()).sum()));rows.append(dict(method=kind,training_objective=float(loss.detach()),same_annotation_10nn_fraction=purity,paired_view_top1=retrieval,effective_rank=rank));maps[kind]=np.array(sim[:n,:n].tolist())
pd.DataFrame(rows).to_csv(root/'examples/objective-metrics.csv',index=False);pd.DataFrame(mass).to_csv(root/'examples/negative-mass.csv',index=False);pd.DataFrame({'cell':a.obs_names[ix],'annotation':labels}).to_csv(root/'examples/batch.csv',index=False)
order=np.argsort(labels);fig,axs=plt.subplots(1,2,figsize=(10,4))
for ax,(kind,m) in zip(axs,maps.items()):
 np.fill_diagonal(m,np.nan);im=ax.imshow(m[np.ix_(order,order)],vmin=-1,vmax=1,cmap='coolwarm');ax.set(title=kind,xlabel='Training cell, annotation-sorted',ylabel='Training cell, annotation-sorted')
fig.colorbar(im,ax=axs.tolist(),fraction=.02,pad=.02)
for ext in ['png','svg']:fig.savefig(root/'figures'/f'contrastive-neighbors.{ext}',dpi=180,bbox_inches='tight')
plt.close(fig);fig,axs=plt.subplots(1,2,figsize=(11,3.7));t=pd.DataFrame(mass)
for label,c in zip(sorted(set(labels)),plt.cm.tab10.colors):
 v=np.sort(t[t.annotation==label].same_annotation_negative_mass);axs[0].step(v,np.arange(1,len(v)+1)/len(v),where='post',c=c,label=label)
axs[0].set(xlabel='Negative softmax mass on same-annotation cells',ylabel='Cumulative fraction');axs[0].legend(frameon=False,fontsize=6)
for metric,c in zip(['same_annotation_10nn_fraction','paired_view_top1','effective_rank'],COLORS):
 vals=[r[metric] for r in rows];axs[1].plot([0,1],np.array(vals)/(12 if metric=='effective_rank' else 1),'o-',c=c,label=metric+(' / 12' if metric=='effective_rank' else ''))
axs[1].set(xticks=[0,1],xticklabels=['One positive','Annotation oracle'],ylabel='Diagnostic value (rank divided by 12)');axs[1].legend(frameon=False,fontsize=7);save(fig,root,'contrastive-audit')
record(root,{'cells':n,'view_noise_sd':.08,'temperature':.2,'training_steps':250,'metrics':rows,'mean_same_annotation_negative_mass':float(t.same_annotation_negative_mass.mean()),'median_same_annotation_negative_mass':float(t.same_annotation_negative_mass.median())},'Processed PBMC PCs; synthetic noisy views; projection trained and audited on the same 128 cells; annotation oracle is supervised, not an unsupervised fix',[source])
