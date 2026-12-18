from common import *
import pandas as pd,math
from fractions import Fraction
root=setup(__file__);rng=np.random.default_rng(17);rows=[]
for n in [4,9,19,49,99,199]:
 scores=rng.uniform(size=(4000,n));k=math.ceil(Fraction(9,10)*(n+1));q=np.sort(scores,axis=1)[:,k-1] if k<=n else np.full(4000,np.inf);naive=np.quantile(scores,.9,axis=1);test=rng.uniform(size=4000)
 for kind,th in [('finite_sample',q),('interpolated',naive)]:
  # Uniform(0,1) test-score CDF gives exact conditional coverage for each threshold.
  coverage=np.minimum(th,1);rows.append(dict(n=n,method=kind,rank=k,mean_conditional_coverage=float(coverage.mean()),empirical_coverage=float((test<=th).mean()),q10=float(np.quantile(coverage,.1)),q90=float(np.quantile(coverage,.9)),infinite_fraction=float(np.isinf(th).mean()),theoretical_mean=1. if kind=='finite_sample' and k>n else k/(n+1) if kind=='finite_sample' else ((n-1)*.9+1)/(n+1)))
r=pd.DataFrame(rows);r.to_csv(root/'examples/coverage-simulation.csv',index=False);assert max(abs(r.mean_conditional_coverage-r.theoretical_mean))<.015
fig,axs=plt.subplots(1,2,figsize=(11,4))
for kind,c in [('finite_sample',COLORS[0]),('interpolated',COLORS[1])]:
 t=r[r.method==kind];axs[0].plot(t.n,t.mean_conditional_coverage,'o-',c=c,label=kind);axs[0].fill_between(t.n,t.q10,t.q90,color=c,alpha=.1);axs[1].plot(t.n,t.infinite_fraction,'o-',c=c,label=kind)
axs[0].axhline(.9,ls=':',c='gray');axs[0].set(xscale='log',xlabel='Calibration observations',ylabel='Coverage against an independent Uniform score',ylim=(.45,1.02));axs[0].legend(frameon=False);axs[1].set(xscale='log',xlabel='Calibration observations',ylabel='Fraction of thresholds equal to infinity');save(fig,root,'quantile-coverage')
example=np.sort(rng.uniform(size=9));proper=example[-1];interp=np.quantile(example,.9);fig,axs=plt.subplots(1,2,figsize=(11,3.5));axs[0].scatter(example,np.arange(1,10),c=COLORS[0]);axs[0].axvline(proper,c=COLORS[0],label='rank 9');axs[0].axvline(interp,c=COLORS[1],label='interpolated');axs[0].set(xlabel='One calibration score draw',ylabel='Order statistic');axs[0].legend(frameon=False)
# Conditional coverage distribution for n=9 is broad even when its average is 90%.
v=np.sort(rng.uniform(size=(4000,9)),axis=1);axs[1].hist(v[:,-1],bins=35,histtype='step',density=True,color=COLORS[0],label='finite sample');axs[1].hist(np.quantile(v,.9,axis=1),bins=35,histtype='step',density=True,color=COLORS[1],label='interpolated');axs[1].set(xlabel='Conditional coverage for one calibration draw',ylabel='Density');axs[1].legend(frameon=False);save(fig,root,'quantile-ranks')
record(root,{'repetitions_per_n':4000,'alpha':.1,'scores':'Independent Uniform(0,1), deliberately known continuous score distribution','summary':rows},'Monte Carlo score experiment; no biological model, residual dataset or interval-width benchmark')
