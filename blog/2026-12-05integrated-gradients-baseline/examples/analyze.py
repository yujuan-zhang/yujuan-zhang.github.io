from common import *
import pandas as pd,torch
from torch import nn
root=setup(__file__);source=root/'examples/gb1.csv';d=pd.read_csv(source);torch.set_num_threads(1);torch.manual_seed(17);torch.set_default_dtype(torch.float64);rng=np.random.default_rng(17)
aas='ACDEFGHIKLMNPQRSTVWY'
def encode(seqs):
 arr=np.zeros((len(seqs),4,20))
 for i,seq in enumerate(seqs):
  for pos,aa in enumerate(seq):arr[i,pos,aas.index(aa)]=1
 return torch.tensor(arr.tolist()).flatten(1)
ids=rng.choice(len(d),20000,replace=False);subset=d.iloc[ids].reset_index(drop=True);train=subset.iloc[:16000];test=subset.iloc[16000:];x=encode(train.sequences);y=torch.tensor(np.log1p(train.fitness.to_numpy()).tolist()).reshape(-1,1)
model=nn.Sequential(nn.Linear(80,64),nn.Tanh(),nn.Linear(64,32),nn.Tanh(),nn.Linear(32,1));opt=torch.optim.Adam(model.parameters(),lr=.003);history=[]
for epoch in range(35):
 order=torch.randperm(len(x))
 for batch in order.split(512):
  opt.zero_grad();loss=(model(x[batch])-y[batch]).square().mean();loss.backward();opt.step()
 history.append(float((model(x)-y).square().mean().detach()))
model.eval();xt=encode(test.sequences);pred=model(xt).detach().flatten();observed=np.log1p(test.fitness.to_numpy());pred_arr=np.array(pred.tolist());qidx=int(np.argmax(observed));query=str(test.iloc[qidx].sequences);queryx=xt[qidx:qidx+1]
baselines={'zero encoding':torch.zeros_like(queryx),'wild type VDGV':encode(['VDGV']),'sequence AAAA':encode(['AAAA'])}
assert 'AAAA' in set(d.sequences)
def ig(base,steps):
 alpha=(torch.arange(steps)+.5)/steps;points=(base+alpha[:,None]*(queryx-base)).requires_grad_();outputs=model(points);grad=torch.autograd.grad(outputs.sum(),points)[0];return (queryx-base)*grad.mean(0)
attrs={};checks=[]
for label,base in baselines.items():
 target=float((model(queryx)-model(base)).detach())
 for steps in [16,64,256,1024]:
  attr=ig(base,steps);residual=abs(float(attr.sum().detach())-target);checks.append(dict(baseline=label,steps=steps,output_difference=target,attribution_sum=float(attr.sum().detach()),completeness_residual=residual))
 attrs[label]=np.array(ig(base,1024).detach().reshape(4,20).tolist())
 assert checks[-1]['completeness_residual']<1e-4
mut=[];wt='VDGV';qpred=float(model(queryx).detach())
for i in range(4):
 s=list(query);s[i]=wt[i];mp=float(model(encode([''.join(s)])).detach());mut.append(dict(position=[39,40,41,54][i],query_aa=query[i],replacement_aa=wt[i],prediction_difference=qpred-mp))
pd.DataFrame(checks).to_csv(root/'examples/completeness.csv',index=False);pd.DataFrame(mut).to_csv(root/'examples/reversion-effects.csv',index=False)
attrs_table=[]
for label,arr in attrs.items():
 for pos in range(4):
  for k,aa in enumerate(aas):attrs_table.append(dict(baseline=label,position=[39,40,41,54][pos],aa=aa,attribution=arr[pos,k]))
pd.DataFrame(attrs_table).to_csv(root/'examples/attributions.csv',index=False);pd.DataFrame({'sequence':test.sequences,'observed_log1p_fitness':observed,'prediction':pred_arr}).to_csv(root/'examples/test-predictions.csv',index=False);subset.to_csv(root/'examples/model-data.csv',index=False);torch.save(model.state_dict(),root/'examples/model-state.pt')
fig,axs=plt.subplots(1,2,figsize=(10,4));hb=axs[0].hexbin(observed,pred_arr,gridsize=40,mincnt=1,bins='log',cmap='magma');fig.colorbar(hb,ax=axs[0],label='Held-out variants (log color scale)');axs[0].plot([0,2.4],[0,2.4],':',c='gray');axs[0].set(xlabel='Measured log(1 + relative fitness)',ylabel='Model prediction',title='Random holdout within a four-site library')
mat=np.stack([a.sum(axis=1) for a in attrs.values()]);bound=abs(mat).max();im=axs[1].imshow(mat,cmap='coolwarm',vmin=-bound,vmax=bound,aspect='auto');fig.colorbar(im,ax=axs[1],label='Summed IG at a position');axs[1].set(xticks=range(4),xticklabels=[39,40,41,54],yticks=range(3),yticklabels=list(attrs),xlabel='GB1 position',title=f'One fixed query: {query}');save(fig,root,'ig-baselines')
fig,axs=plt.subplots(1,2,figsize=(11,4))
for (label,a),c in zip(attrs.items(),COLORS):axs[0].plot([39,40,41,54],a.sum(axis=1),'o-',label=label,c=c)
axs[0].scatter([m['position'] for m in mut],[m['prediction_difference'] for m in mut],marker='x',s=55,c='black',label='Single-position WT reversion');axs[0].set(xlabel='GB1 position',ylabel='Model-output difference / attribution');axs[0].legend(frameon=False,fontsize=7)
for label,c in zip(baselines,COLORS):
 t=pd.DataFrame(checks);v=t[t.baseline==label];axs[1].loglog(v.steps,np.maximum(v.completeness_residual,1e-16),'o-',c=c,label=label)
axs[1].set(xlabel='Midpoint integration steps',ylabel='Absolute completeness residual');axs[1].legend(frameon=False,fontsize=7);save(fig,root,'ig-diagnostics')
record(root,{'sampled_variants':20000,'train_variants':16000,'test_variants':4000,'epochs':35,'test_rmse_log1p':float(np.sqrt(np.mean((observed-pred_arr)**2))),'test_spearman':float(pd.Series(observed).corr(pd.Series(pred_arr),method='spearman')),'query':query,'query_measured_fitness':float(test.iloc[qidx].fitness),'query_prediction_log1p':qpred,'checks':checks,'reversions':mut,'training_mse_final':history[-1]},'Measured GB1 table; actual fitted small MLP; explanations of model outputs, not causal protein effects',[source])
