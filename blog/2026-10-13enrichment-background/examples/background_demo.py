"""Constructed ORA example; no biological measurements. Standard library only."""
from math import lgamma, exp, fsum
import json
from pathlib import Path

def logchoose(n,k):
    if not 0 <= k <= n: return float('-inf')
    return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)

def ora(N,K,n,k):
    assert 0<=K<=N and 0<=n<=N
    assert max(0,n-(N-K))<=k<=min(n,K)
    tail=fsum(exp(logchoose(K,i)+logchoose(N-K,n-i)-logchoose(N,n))
        for i in range(k,min(n,K)+1))
    return {'N':N,'K':K,'n':n,'k':k,'expected':n*K/N,
        'fold_enrichment':(k/n)/(K/N),'pvalue':min(1.0,tail)}

if __name__=='__main__':
    results={'tested_genes':ora(2000,400,100,20),
             'whole_genome':ora(20000,500,100,20)}
    assert results['tested_genes']['pvalue']>0.1
    assert results['whole_genome']['pvalue']<1e-8
    assert abs(results['tested_genes']['fold_enrichment']-1)<1e-12
    assert ora(10,4,3,2)['pvalue'] == ora(10,4,3,2)['pvalue']
    # Direct combinatorics checks the implementation on a small problem.
    from math import comb
    exact=sum(comb(4,i)*comb(6,3-i)/comb(10,3) for i in range(2,4))
    assert abs(ora(10,4,3,2)['pvalue']-exact)<1e-12
    print(json.dumps(results,indent=2))
