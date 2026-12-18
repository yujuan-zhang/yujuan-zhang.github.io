from common import *
import sys,anndata as ad,pandas as pd,torch
from sklearn.preprocessing import StandardScaler,LabelEncoder
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score,log_loss
from torch import nn
import torch.nn.functional as F
root=setup(__file__);source=Path(sys.argv[1]);assert hashlib.sha256(source.read_bytes()).hexdigest()=='0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38', 'Unexpected processed PBMC artifact';a=ad.read_h5ad(source);Z=a.obsm['X_pca'][:,:30].astype(float);labels=LabelEncoder().fit_transform(a.obs['louvain'].astype(str));classes=list(LabelEncoder().fit(a.obs['louvain'].astype(str)).classes_);tr,te=train_test_split(np.arange(len(a)),test_size=.4,stratify=labels,random_state=17);sc=StandardScaler().fit(Z[tr]);Z=sc.transform(Z);teacher=LogisticRegression(C=1,max_iter=2000).fit(Z[tr],labels[tr]);teacher_logits=teacher.decision_function(Z);torch.set_default_dtype(torch.float64);torch.set_num_threads(1);X=torch.tensor(Z[:,:5].tolist());Y=torch.tensor(labels.tolist());TL=torch.tensor(teacher_logits.tolist());rows=[];gradients=[];recalls=[];tri=torch.tensor(tr.tolist());tei=torch.tensor(te.tolist())
for seed in [17,18]:
 for T in [1.,2.,4.,8.]:
  for scaled in [False,True]:
   torch.manual_seed(seed);student=nn.Linear(5,8);opt=torch.optim.SGD(student.parameters(),lr=.2)
   if seed==17 and not scaled:
    z=student(X[tri]);soft=F.kl_div(F.log_softmax(z/T,dim=1),F.softmax(TL[tri]/T,dim=1),reduction='batchmean');g=torch.autograd.grad(soft,z)[0];gradients.append({'temperature':T,'raw_logit_gradient_l2':float(g.norm()),'T2_scaled_logit_gradient_l2':float((T*T*g).norm())})
   for epoch in range(250):
    opt.zero_grad();z=student(X[tri]);hard=F.cross_entropy(z,Y[tri]);soft=F.kl_div(F.log_softmax(z/T,dim=1),F.softmax(TL[tri]/T,dim=1),reduction='batchmean');loss=.5*hard+.5*(T*T if scaled else 1)*soft;loss.backward();opt.step()
   with torch.no_grad():prob=np.array(student(X[tei]).softmax(1).tolist());pred=prob.argmax(1)
   rows.append(dict(seed=seed,T=T,scaled=scaled,accuracy=accuracy_score(labels[te],pred),nll=log_loss(labels[te],prob,labels=np.arange(8))))
   if seed==17 and T==4:
    for c in range(8):idx=labels[te]==c;recalls.append(dict(method='student_scaled' if scaled else 'student_unscaled',cell_type=classes[c],n=int(idx.sum()),recall=float((pred[idx]==c).mean())))
for c in range(8):idx=labels[te]==c;recalls.append(dict(method='teacher',cell_type=classes[c],n=int(idx.sum()),recall=float((teacher.predict(Z[te])[idx]==c).mean())))
baseline=[]
for seed in [17,18]:
 torch.manual_seed(seed);student=nn.Linear(5,8);opt=torch.optim.SGD(student.parameters(),lr=.2)
 for epoch in range(250):
  opt.zero_grad();loss=F.cross_entropy(student(X[tri]),Y[tri]);loss.backward();opt.step()
 with torch.no_grad():prob=np.array(student(X[tei]).softmax(1).tolist())
 baseline.append(dict(seed=seed,accuracy=accuracy_score(labels[te],prob.argmax(1)),nll=log_loss(labels[te],prob,labels=np.arange(8))))
pd.DataFrame(baseline).to_csv(root/'examples/hard-label-baseline.csv',index=False)
r=pd.DataFrame(rows);r.to_csv(root/'examples/student-metrics.csv',index=False);pd.DataFrame(gradients).to_csv(root/'examples/initial-gradients.csv',index=False);pd.DataFrame(recalls).to_csv(root/'examples/class-recall.csv',index=False)
fig,axs=plt.subplots(1,3,figsize=(13,3.8));g=pd.DataFrame(gradients);axs[0].loglog(g.temperature,g.raw_logit_gradient_l2,'o-',c=COLORS[1],label='Raw KL');axs[0].loglog(g.temperature,g.T2_scaled_logit_gradient_l2,'o-',c=COLORS[0],label='T² × KL');axs[0].set(xlabel='Temperature',ylabel='Initial student-logit gradient L2');axs[0].legend(frameon=False,fontsize=8)
for scaled,c in [(False,COLORS[1]),(True,COLORS[0])]:
 t=r[r.scaled==scaled].groupby('T').mean(numeric_only=True);axs[1].plot(t.index,t.accuracy,'o-',c=c,label=str(scaled));axs[2].plot(t.index,t.nll,'o-',c=c,label='T²' if scaled else 'Unscaled')
axs[1].set(xlabel='Temperature',ylabel='Reference-annotation agreement');axs[2].set(xlabel='Temperature',ylabel='Test NLL');axs[2].legend(frameon=False);save(fig,root,'distillation-audit')
fig,ax=plt.subplots(figsize=(10,4));tab=pd.DataFrame(recalls).pivot(index='cell_type',columns='method',values='recall');im=ax.imshow(tab,cmap='YlGnBu',vmin=0,vmax=1,aspect='auto');fig.colorbar(im,ax=ax,label='Recall against archived annotation');ax.set(xticks=range(3),xticklabels=tab.columns,yticks=range(8),yticklabels=tab.index,title='T=4, seed 17; teacher sees 30 PCs, student sees 5');save(fig,root,'distillation-classes')
record(root,{'n_train':len(tr),'n_test':len(te),'teacher_accuracy':float(accuracy_score(labels[te],teacher.predict(Z[te]))),'hard_only_baseline':baseline,'teacher_nll':float(log_loss(labels[te],teacher.predict_proba(Z[te]))),'student_metrics':rows,'initial_gradients':gradients,'class_recall':recalls},'Processed PBMC archived PCs and Louvain annotations; actual logistic teacher / linear student fits; not independent biological truth',[source])
