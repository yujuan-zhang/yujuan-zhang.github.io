from common import *
import torch,copy,pandas as pd
from torch import nn
import torch.nn.functional as F
root=setup(__file__);torch.set_num_threads(1);torch.manual_seed(17);torch.set_default_dtype(torch.float64)
lengths=[7,13,29,61,11];vocab=20
xs=[torch.randint(vocab,(n,)) for n in lengths];ys=[(x+torch.arange(len(x)))%3 for x in xs]
class Model(nn.Module):
 def __init__(self):super().__init__();self.embedding=nn.Embedding(vocab,8);self.head=nn.Linear(8,3)
 def forward(self,x):return self.head(self.embedding(x))
original=Model();total=sum(lengths)
def calculate(strategy):
 m=copy.deepcopy(original);m.zero_grad()
 if strategy=='full':F.cross_entropy(m(torch.cat(xs)),torch.cat(ys),reduction='mean').backward()
 else:
  for x,y in zip(xs,ys):
   loss=F.cross_entropy(m(x),y,reduction='sum')
   divisor=len(xs)*len(x) if strategy=='mean_of_means' else total
   (loss/divisor).backward()
 grad=torch.cat([p.grad.flatten() for p in m.parameters()]);opt=torch.optim.SGD(m.parameters(),lr=.1);opt.step();params=torch.cat([p.detach().flatten() for p in m.parameters()]);return grad,params
full,fp=calculate('full');rows=[];allgrad={}
for strategy in ['full','sum_over_total','mean_of_means']:
 g,p=calculate(strategy);err=g-full;allgrad[strategy]=np.array(g.tolist());rows.append(dict(strategy=strategy,gradient_max_abs_error=float(err.abs().max()),gradient_relative_l2=float(torch.linalg.vector_norm(err)/torch.linalg.vector_norm(full)),gradient_cosine=float(F.cosine_similarity(g,full,dim=0)),parameter_max_abs_error=float((p-fp).abs().max())))
assert rows[1]['gradient_max_abs_error']<1e-12;assert rows[2]['gradient_relative_l2']>.01
pd.DataFrame(rows).to_csv(root/'examples/gradient-check.csv',index=False);pd.DataFrame(allgrad).to_csv(root/'examples/parameter-gradients.csv',index=False)
# Continuously vary one sequence length; explicitly recompute data and model comparison.
curve=[];oldxs,oldys=xs,ys
for last in [7,15,31,63,127]:
 xs=[oldxs[0],torch.arange(last)%20];ys=[oldys[0],(xs[1]+torch.arange(last))%3];lengths_now=[len(x) for x in xs];total=sum(lengths_now);f,_=calculate('full');g,_=calculate('mean_of_means');curve.append(dict(long_length=last,relative_error=float(torch.linalg.vector_norm(g-f)/torch.linalg.vector_norm(f))))
xs,ys=oldxs,oldys;total=sum(lengths)
fig,axs=plt.subplots(1,3,figsize=(12,3.7))
for k,c in [('sum_over_total',COLORS[0]),('mean_of_means',COLORS[1])]:axs[0].scatter(np.array(full.tolist()),allgrad[k],s=8,alpha=.5,c=c,label=k)
lims=[min(full.min().item(),allgrad['mean_of_means'].min()),max(full.max().item(),allgrad['mean_of_means'].max())];axs[0].plot(lims,lims,':',c='gray');axs[0].set(xlabel='Full-batch gradient',ylabel='Accumulated gradient');axs[0].legend(fontsize=7,frameon=False)
errors=np.abs(allgrad['mean_of_means']-np.array(full.tolist()));axs[1].plot(np.arange(len(full)),errors,c=COLORS[1],lw=.8);axs[1].set(xlabel='Flattened parameter index',ylabel='Absolute gradient difference')
axs[2].plot([r['long_length'] for r in curve],[r['relative_error'] for r in curve],'o-',c=COLORS[1]);axs[2].set(xlabel='Second sequence length (first = 7)',ylabel='Relative gradient error');save(fig,root,'gradient-audit')
fig,axs=plt.subplots(1,2,figsize=(10,3.5));idx=np.arange(5);axs[0].plot(idx,np.array(lengths)/sum(lengths),'o-',c=COLORS[0],label='Per-token objective');axs[0].plot(idx,np.repeat(.2,5),'o-',c=COLORS[1],label='Equal microbatch objective');axs[0].set(xticks=idx,xticklabels=lengths,xlabel='Valid residues in each microbatch',ylabel='Share of objective');axs[0].legend(frameon=False)
weights=np.concatenate([np.repeat(1/(5*n),n) for n in lengths]);axs[1].plot(weights,c=COLORS[1]);axs[1].axhline(1/sum(lengths),c=COLORS[0]);axs[1].set(xlabel='Residue index across five sequences',ylabel='Weight assigned to one residue');save(fig,root,'token-weights')
record(root,{'lengths':lengths,'valid_tokens':sum(lengths),'parameter_count':len(full),'checks':rows,'length_sensitivity':curve},'Synthetic amino-acid token sequences; actual PyTorch backward and SGD update; deterministic token classifier')
