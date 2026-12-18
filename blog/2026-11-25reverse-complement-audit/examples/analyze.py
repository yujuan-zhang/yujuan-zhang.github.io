from common import *
import torch,pandas as pd
from torch import nn
import torch.nn.functional as F
root=setup(__file__);torch.set_num_threads(1);torch.set_default_dtype(torch.float64);rng=np.random.default_rng(17);alphabet='ACGT';motif='GATAA';rcmotif='TTATC';N=600;L=96;sequences=[];labels=[]
for _ in range(N):
 s=list(rng.choice(list(alphabet),size=L));pos=int(rng.integers(8,L-8));m=motif if rng.random()<.5 else rcmotif;s[pos:pos+5]=m;s=''.join(s);y=np.zeros(L,dtype=int)
 for j in range(L-4):
  if s[j:j+5]==motif:y[j+2]=1
  if s[j:j+5]==rcmotif:y[j+2]=2
 sequences.append(s);labels.append(y)
x=torch.tensor(np.eye(4)[np.array([[alphabet.index(a) for a in s] for s in sequences])].transpose(0,2,1).tolist());y=torch.tensor(np.stack(labels).tolist(),dtype=torch.long);tr=torch.arange(450);te=torch.arange(450,600)
def rcx(v):return v[:,[3,2,1,0],:].flip(-1)
def rcy(v):return torch.tensor([0,2,1])[v.flip(-1)]
assert torch.equal(rcx(rcx(x)),x) and torch.equal(rcy(rcy(y)),y)
# Identity is also an involution; round-trip alone cannot establish semantic correctness.
assert torch.equal(y,y)
rows=[];curves=[];cases={}
for seed in [17,18,19]:
 for kind in ['correct_RC_targets','copied_targets']:
  torch.manual_seed(seed);model=nn.Sequential(nn.Conv1d(4,16,5,padding=2),nn.ReLU(),nn.Conv1d(16,3,1));opt=torch.optim.Adam(model.parameters(),lr=.01);inputs=torch.cat([x[tr],rcx(x[tr])]);targets=torch.cat([y[tr],rcy(y[tr]) if kind=='correct_RC_targets' else y[tr]])
  for epoch in range(35):
   order=torch.randperm(len(inputs))
   for ids in order.split(75):opt.zero_grad();loss=F.cross_entropy(model(inputs[ids]),targets[ids],weight=torch.tensor([1.,15.,15.]));loss.backward();opt.step()
  with torch.no_grad():
   pred=model(x[te]).argmax(1);truth=y[te];tp=int(((pred==truth)&(truth>0)).sum());fp=int(((pred>0)&(pred!=truth)).sum());fn=int(((truth>0)&(pred!=truth)).sum());f1=2*tp/max(1,2*tp+fp+fn);rcpred=model(rcx(x[te])).argmax(1);agreement=float((rcy(rcpred)==pred).double().mean())
   prob=model(x[te]).softmax(1);rprob=model(rcx(x[te])).softmax(1)[:,[0,2,1],:].flip(-1);equivariance=float((prob-rprob).abs().mean())
  rows.append(dict(seed=seed,method=kind,event_f1=f1,tp=tp,fp=fp,fn=fn,all_position_RC_agreement=agreement,probability_RC_MAE=equivariance))
  if seed==17:cases[kind]=np.array(prob[0,1:].tolist())
pd.DataFrame(rows).to_csv(root/'examples/RC-model-metrics.csv',index=False);pd.DataFrame({'sequence':sequences,'split':['train']*450+['test']*150}).to_csv(root/'examples/sequences.csv',index=False)
fig,axs=plt.subplots(3,1,figsize=(12,6),sharex=True);truth=np.array(y[te[0]].tolist());axs[0].plot(np.arange(L),truth==1,c=COLORS[0],label='GATAA center');axs[0].plot(np.arange(L),-(truth==2).astype(int),c=COLORS[1],label='TTATC center');axs[0].legend(fontsize=7,frameon=False);axs[0].set(ylabel='Constructed target')
for ax,(kind,p) in zip(axs[1:],cases.items()):ax.plot(p[0],c=COLORS[0]);ax.plot(-p[1],c=COLORS[1]);ax.set(ylabel=kind)
axs[-1].set(xlabel='Original sequence position');save(fig,root,'RC-profiles')
fig,axs=plt.subplots(1,2,figsize=(10,3.7));r=pd.DataFrame(rows)
for metric,ax in zip(['event_f1','probability_RC_MAE'],axs):
 for seed,c in zip([17,18,19],COLORS):
  t=r[r.seed==seed];ax.plot([0,1],t[metric],'o-',c=c,label=f'seed {seed}')
 ax.set(xticks=[0,1],xticklabels=['Correct target transform','Copy original target'],ylabel=metric)
axs[0].legend(frameon=False);save(fig,root,'RC-audit')
record(root,{'synthetic_sequences':N,'train_originals':450,'test_originals':150,'length':L,'teacher_rule':'Exact motif-center events: GATAA plus, TTATC minus; no binding experiment','metrics':rows},'Synthetic DNA and explicit motif-center targets; six trained small CNNs; augmentation performed after split')
