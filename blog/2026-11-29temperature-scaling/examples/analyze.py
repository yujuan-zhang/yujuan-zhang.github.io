from common import *
from sklearn.ensemble import HistGradientBoostingClassifier
from scipy.special import expit
root=prepare();X,y,tr,cal,te=clinical(root)
model=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=7,min_samples_leaf=15,l2_regularization=1,random_state=17).fit(X[tr],y[tr])
zc=model.decision_function(X[cal]);zt=model.decision_function(X[te])
objective=lambda logT:log_loss(y[cal],expit(zc/np.exp(logT)),labels=[0,1])
opt=minimize_scalar(objective,bounds=(np.log(.1),np.log(10)),method='bounded');T=float(np.exp(opt.x))
p0=expit(zt);p1=expit(zt/T);before=metrics(y[te],p0);after=metrics(y[te],p1)
assert np.array_equal(p0>=.5,p1>=.5)
assert abs(before['auroc']-after['auroc'])<1e-12
pd.DataFrame({'row_id':te,'malignant':y[te],'logit':zt,'before':p0,'after':p1}).to_csv(root/'examples'/'test-predictions.csv',index=False)
# Paired test bootstrap is descriptive uncertainty for this fixed fit/split.
eps=1e-12
loss=lambda p:-(y[te]*np.log(np.clip(p,eps,1-eps))+(1-y[te])*np.log1p(-np.clip(p,eps,1-eps)))
delta=loss(p1)-loss(p0);rng=np.random.default_rng(19)
boot=np.array([delta[rng.integers(len(te),size=len(te))].mean() for _ in range(2000)])
ci=np.quantile(boot,[.025,.975]);pd.DataFrame({'delta_nll':boot}).to_csv(root/'examples'/'paired-bootstrap.csv',index=False)
fig,ax=plt.subplots(1,3,figsize=(13.8,4.1),layout='constrained')
ts=np.geomspace(.1,10,150);ax[0].plot(ts,[objective(np.log(t)) for t in ts],c=C[0],lw=2);ax[0].axvline(T,c=C[1],ls='--',label=f'Fitted T = {T:.2f}');ax[0].axvline(1,c='#999',ls=':');ax[0].set(xscale='log',xlabel='Temperature T',ylabel='Calibration-set NLL',title='A. Fit one parameter on 100 held-out rows');ax[0].legend(fontsize=8)
reliability(ax[1],y[te],p0,'Before',C[0]);reliability(ax[1],y[te],p1,'After',C[1]);ax[1].set_title('B. Test reliability: counts + Wilson intervals');ax[1].legend(fontsize=8)
wrong=(p0>=.5)!=y[te];ax[2].scatter(p0,p1,c=np.where(y[te],C[1],C[0]),s=16,alpha=.7);ax[2].scatter(p0[wrong],p1[wrong],facecolors='none',edgecolors='black',s=55,label='Wrong at 0.5');ax[2].plot([0,1],[0,1],'--',c='#bbb');ax[2].set(xlabel='Before P(malignant)',ylabel='After P(malignant)',title='C. Same decisions, different confidence');ax[2].legend(fontsize=8)
save(fig,root,'calibration-audit')
fig,ax=plt.subplots(1,2,figsize=(10.5,3.8),layout='constrained');order=np.argsort(delta);ax[0].scatter(np.arange(len(te)),delta[order],c=np.where(wrong[order],C[1],C[0]),s=13);ax[0].axhline(0,c='#aaa',lw=1);ax[0].set(xlabel='Test rows, ordered by change',ylabel='After − before NLL per row',title='A few confident mistakes can dominate NLL')
ax[1].plot(np.sort(boot),np.linspace(0,1,len(boot)),c=C[0],lw=2);ax[1].axvline(0,c='#999',ls='--');ax[1].axvspan(*ci,color=C[0],alpha=.12);ax[1].set(xlabel='Paired bootstrap mean ΔNLL',ylabel='Empirical cumulative probability',title='Fixed-fit uncertainty, not external validation');save(fig,root,'calibration-errors')
write_result(root,{'dataset':'WDBC','split':{'train':len(tr),'calibration':len(cal),'test':len(te)},'positive':'malignant','temperature':T,'test_before':before,'test_after':after,'paired_delta_nll_ci95':ci.tolist(),'calibration_nll_before':objective(0),'calibration_nll_after':objective(np.log(T))},root/'examples/input-wdbc.csv')
