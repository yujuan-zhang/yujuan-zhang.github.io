from common import *
import pandas as pd
from scipy.optimize import minimize
from scipy.special import log_ndtr
root=setup(__file__)
def fit(x,observed,censored,limit,kind):
 X=np.c_[np.ones(len(x)),x]
 if kind=='clipped':return np.r_[np.linalg.lstsq(X,observed,rcond=None)[0],np.log(np.std(observed-X@np.linalg.lstsq(X,observed,rcond=None)[0]))]
 if kind=='discard':
  beta=np.linalg.lstsq(X[~censored],observed[~censored],rcond=None)[0]
  return np.r_[beta,np.log(np.std(observed[~censored]-X[~censored]@beta))]
 def obj(theta):
  mu=X@theta[:2];sd=np.exp(theta[2]);z=(observed-mu)/sd
  terms=np.where(censored,-log_ndtr((mu-limit)/sd),.5*z*z+np.log(sd)+.5*np.log(2*np.pi))
  return terms.mean()
 initial=np.r_[np.linalg.lstsq(X,observed,rcond=None)[0],np.log(.7)];r=minimize(obj,initial,method='L-BFGS-B',bounds=[(None,None),(None,None),(-4,2)])
 assert r.success,r.message
 return r.x
rows=[];example=None;truth=np.array([1.,1.5]);sigma=.45
for rep in range(80):
 rng=np.random.default_rng(200+rep);x=rng.uniform(-1,1,600);latent=1+1.5*x+rng.normal(0,sigma,len(x));
 for limit in [.5,1.,1.5,2.]:
  cens=latent>limit;observed=np.minimum(latent,limit)
  for kind in ['clipped','discard','censored']:
   theta=fit(x,observed,cens,limit,kind);rows.append(dict(rep=rep,limit=limit,kind=kind,censored_fraction=float(cens.mean()),intercept=theta[0],slope=theta[1],fitted_sd=float(np.exp(theta[2])),mean_curve_rmse=float(np.sqrt(np.mean((np.c_[np.ones(len(x)),x]@(theta[:2]-truth))**2)))))
   if rep==0 and limit==1.5:
    if example is None:example={'x':x,'latent':latent,'observed':observed,'censored':cens,'fits':{}}
    example['fits'][kind]=theta
r=pd.DataFrame(rows);r.to_csv(root/'examples/simulation-fits.csv',index=False);summ=r.groupby(['limit','kind'])[['censored_fraction','intercept','slope','mean_curve_rmse']].mean().reset_index()
pd.DataFrame({k:v for k,v in example.items() if k!='fits'}).to_csv(root/'examples/example-observations.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4));x=example['x'];grid=np.linspace(-1,1,200);idx=~example['censored'];axs[0].scatter(x[idx],example['observed'][idx],s=7,alpha=.35,c='#888');axs[0].scatter(x[~idx],example['observed'][~idx],s=12,marker='^',c=COLORS[1],alpha=.45,label='Right-censored observations');axs[0].plot(grid,1+1.5*grid,'k--',label='True conditional mean')
for (kind,theta),c in zip(example['fits'].items(),COLORS):axs[0].plot(grid,theta[0]+theta[1]*grid,c=c,label=kind)
axs[0].axhline(1.5,c='gray',ls=':');axs[0].set(xlabel='Simulated covariate x',ylabel='log10(IC50 / μM)',title='One simulated assay, limit = 10^1.5 μM');axs[0].legend(fontsize=7,frameon=False)
for kind,c in zip(['clipped','discard','censored'],COLORS):
 t=r[r.kind==kind].groupby('limit').mean(numeric_only=True);axs[1].plot(t.censored_fraction,t.slope,'o-',c=c,label=kind)
axs[1].axhline(1.5,c='black',ls='--');axs[1].set(xlabel='Mean fraction right-censored',ylabel='Mean estimated slope',title='80 independently simulated training datasets');axs[1].legend(frameon=False);save(fig,root,'censoring-fits')
fig,axs=plt.subplots(1,2,figsize=(10,3.7))
for kind,c in zip(['clipped','discard','censored'],COLORS):
 t=r[(r.limit==1.5)&(r.kind==kind)];v=np.sort(t.slope);axs[0].step(v,np.arange(1,81)/80,where='post',c=c,label=kind)
 for lim in [.5,1,1.5,2]:
  vals=r[(r.limit==lim)&(r.kind==kind)].mean_curve_rmse;axs[1].scatter(np.repeat(lim+{'clipped':-.04,'discard':0,'censored':.04}[kind],len(vals)),vals,s=6,alpha=.2,c=c)
axs[0].axvline(1.5,c='black',ls='--');axs[0].set(xlabel='Estimated slope at limit = 1.5',ylabel='Fraction of simulated datasets');axs[0].legend(frameon=False);axs[1].set(xlabel='Censoring limit in log10(μM)',ylabel='RMSE against true conditional mean');save(fig,root,'censoring-diagnostics')
record(root,{'true_intercept':1.,'true_slope':1.5,'true_sd':sigma,'repetitions':80,'n_per_repetition':600,'summary':summ.to_dict('records'),'example_fits':{k:v.tolist() for k,v in example['fits'].items()}},'Explicitly simulated IC50-like responses; fixed administrative censoring; fitted Gaussian linear likelihood')
