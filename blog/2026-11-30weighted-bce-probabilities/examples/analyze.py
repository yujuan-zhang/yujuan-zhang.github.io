from common import *
from sklearn.metrics import roc_curve,precision_recall_curve
root=prepare();X,y,tr,cal,te=clinical(root)
scaler=StandardScaler().fit(X[tr]);a=scaler.transform(X[tr]);b=scaler.transform(X[te])
unweighted=LogisticRegression(C=1,max_iter=2000).fit(a,y[tr])
w=5.;weighted=LogisticRegression(C=1,max_iter=2000,class_weight={0:1,1:w}).fit(a,y[tr])
p=unweighted.predict_proba(b)[:,1];q=weighted.predict_proba(b)[:,1];corrected=q/(w-(w-1)*q)
rows=[]
for name,score in [('Unweighted',p),('Positive weight 5',q),('Weight 5, inverse corrected',corrected)]:
 m=metrics(y[te],score);tn,fp,fn,tp=confusion_matrix(y[te],score>=.5).ravel();rows.append(dict(model=name,**m,tp=int(tp),fp=int(fp),fn=int(fn),tn=int(tn)))
pd.DataFrame(rows).to_csv(root/'examples'/'metrics.csv',index=False)
pd.DataFrame({'row_id':te,'malignant':y[te],'unweighted':p,'weighted':q,'corrected':corrected}).to_csv(root/'examples'/'test-predictions.csv',index=False)
# A positive class multiplier changes the effective regularization scale as well.
adjustedC=1/np.mean(np.where(y[tr]==1,w,1))
control=LogisticRegression(C=adjustedC,max_iter=2000,class_weight={0:1,1:w}).fit(a,y[tr]);qc=control.predict_proba(b)[:,1];control_score=qc/(w-(w-1)*qc)
fig,ax=plt.subplots(1,3,figsize=(13.8,4),layout='constrained')
ax[0].scatter(p,q,c=np.where(y[te],C[1],C[0]),s=17,alpha=.6);ax[0].plot([0,1],[0,1],'--',color='#aaa');ax[0].axhline(.5,c='#ccc');ax[0].axvline(.5,c='#ccc');ax[0].set(xlabel='Unweighted P(malignant)',ylabel='Weighted output q',title='A. Training weights move probabilities')
for name,score,col in [('Unweighted',p,C[0]),('Weighted',q,C[1]),('Inverse corrected',corrected,C[2])]:reliability(ax[1],y[te],score,name,col)
ax[1].set_title('B. Algebra does not guarantee calibration');ax[1].legend(fontsize=8)
thresholds=np.linspace(.02,.98,120)
for name,score,col in [('Unweighted',p,C[0]),('Weighted',q,C[1]),('Corrected',corrected,C[2])]:
 sens=[np.mean(score[y[te]==1]>=t) for t in thresholds];spec=[np.mean(score[y[te]==0]<t) for t in thresholds];ax[2].plot(thresholds,sens,c=col,label=name+' sensitivity');ax[2].plot(thresholds,spec,c=col,ls='--',alpha=.7)
ax[2].set(xlabel='Decision threshold',ylabel='Rate on the fixed test set',ylim=(0,1.04),title='C. Threshold and weighting are different choices');ax[2].legend(fontsize=7);save(fig,root,'weighting-audit')
fig,ax=plt.subplots(1,2,figsize=(10.4,4),layout='constrained');features=load_breast_cancer().feature_names
coef0=unweighted.coef_[0];coef1=weighted.coef_[0];ax[0].scatter(coef0,coef1,c=C[0],s=25);mx=max(abs(coef0).max(),abs(coef1).max());ax[0].plot([-mx,mx],[-mx,mx],'--',c='#aaa')
for i in np.argsort(abs(coef1-coef0))[-5:]:ax[0].annotate(features[i],(coef0[i],coef1[i]),fontsize=7,xytext=(3,3),textcoords='offset points')
ax[0].set(xlabel='Unweighted coefficient',ylabel='Weighted coefficient',title='The fitted slopes also change')
ax[1].scatter(p,corrected,c=C[1],s=14,alpha=.6,label='Same C');ax[1].scatter(p,control_score,c=C[2],s=14,alpha=.6,label='Penalty-scale control');ax[1].plot([0,1],[0,1],'--',c='#aaa');ax[1].set(xlabel='Unweighted output',ylabel='Inverse-corrected weighted output',title='Undoing the intercept shift is not a refit');ax[1].legend(fontsize=8);save(fig,root,'weighting-coefficients')
write_result(root,{'split':{'train':len(tr),'unused_calibration':len(cal),'test':len(te)},'positive_weight':w,'metrics':rows,'penalty_control_C':float(adjustedC),'penalty_control_corrected':metrics(y[te],control_score),'corrected_minus_unweighted_abs_mean':float(np.mean(abs(corrected-p)))},root/'examples/input-wdbc.csv')
