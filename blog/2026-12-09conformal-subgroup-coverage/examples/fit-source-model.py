from pathlib import Path
import numpy as np,pandas as pd,json
from sklearn.ensemble import HistGradientBoostingClassifier,HistGradientBoostingRegressor
from sklearn.isotonic import IsotonicRegression
s=Path(__file__).resolve().parent;d=pd.read_csv(s/'gb1.csv');aa='ACDEFGHIKLMNPQRSTVWY';X=np.array([[aa.index(a) for a in seq] for seq in d.sequences]);y=(d.fitness>=1).astype(int).to_numpy();rng=np.random.default_rng(17)
# Disjoint balanced development/calibration sets, with source sampling prevalence exactly 1/2.
pos=rng.permutation(np.flatnonzero(y));neg=rng.permutation(np.flatnonzero(1-y));n=min(3500,len(pos)//3,len(neg)//3);caln=min(1000,len(pos)//6);tr=np.r_[pos[:n],neg[:n]];ca=np.r_[pos[n:n+caln],neg[n:n+caln]];te=np.setdiff1d(np.arange(len(d)),np.r_[tr,ca]);model=HistGradientBoostingClassifier(categorical_features=[0,1,2,3],max_iter=100,max_leaf_nodes=15,l2_regularization=1,random_state=17).fit(X[tr],y[tr]);iso=IsotonicRegression(out_of_bounds='clip').fit(model.predict_proba(X[ca])[:,1],y[ca]);p=np.clip(iso.predict(model.predict_proba(X[te])[:,1]),1e-6,1-1e-6)
r=pd.DataFrame({'sequence':d.sequences.iloc[te].to_numpy(),'fitness':d.fitness.iloc[te].to_numpy(),'label':y[te],'score':p});r.to_csv(s/'gb1-screen-scores.csv',index=False);print('Classifier',{'positive_total':len(pos),'train_each':n,'cal_each':caln,'test_n':len(te),'test_positive':int(y[te].sum())})
# An independent regression pipeline for conformal group diagnostics.
ids=rng.permutation(len(d));tr=ids[:20000];ca=ids[20000:23000];te=ids[23000:33000];reg=HistGradientBoostingRegressor(categorical_features=[0,1,2,3],max_iter=150,max_leaf_nodes=15,l2_regularization=1,random_state=17).fit(X[tr],np.log1p(d.fitness.to_numpy()[tr]));rows=[]
for kind,ix in [('calibration',ca),('test',te)]:
 for i,pred in zip(ix,reg.predict(X[ix])):rows.append({'sequence':d.sequences.iloc[i],'split':kind,'observed_log1p':float(np.log1p(d.fitness.iloc[i])),'prediction':pred,'distance':sum(a!=b for a,b in zip(d.sequences.iloc[i],'VDGV'))})
pd.DataFrame(rows).to_csv(s/'gb1-regression-scores.csv',index=False)
# Preserve fitting code as provenance, not just predictions.
