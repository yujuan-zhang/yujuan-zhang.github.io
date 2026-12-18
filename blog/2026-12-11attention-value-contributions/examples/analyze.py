from common import *
from protein_encoder import *
import pandas as pd
from scipy.stats import spearmanr
from torch import nn
root=setup(__file__);torch.set_default_dtype(torch.float64);torch.set_num_threads(1);torch.manual_seed(17);source=root/'examples/hbb.fasta';record_seq=load_sequences(source)[0];L=len(record_seq.seq);embedding=nn.Embedding(21,24,padding_idx=0);mha=nn.MultiheadAttention(24,3,dropout=0,bias=False,batch_first=True).eval();readout=torch.randn(24);x,_=encode([record_seq],L,embedding);q=64
with torch.no_grad():
 out,att=mha(x,x,x,need_weights=True,average_attn_weights=False);output=float(out[0,q]@readout);V=(x[0]@mha.in_proj_weight[48:].T).reshape(L,3,8);a=att[0,:,q,:];contributions=torch.stack([a[h]*(V[:,h,:]@(mha.out_proj.weight[:,h*8:(h+1)*8].T@readout)) for h in range(3)])
reconstructed=float(contributions.sum());assert abs(reconstructed-output)<1e-12
mean_a=np.array(a.mean(0).tolist());terms=np.array(contributions.sum(0).tolist());mut=[]
with torch.no_grad():
 for i,aa in enumerate(str(record_seq.seq)):
  changed=x.clone();changed[0,i]+=embedding.weight[1]-embedding.weight[AA.index(aa)+1];z,_=mha(changed,changed,changed,need_weights=False);mut.append(output-float(z[0,q]@readout))
r=pd.DataFrame({'position':np.arange(1,L+1),'residue':list(str(record_seq.seq)),'mean_attention':mean_a,'direct_term':terms,'alanine_output_difference':mut});r.to_csv(root/'examples/residue-audit.csv',index=False)
fig,axs=plt.subplots(3,1,figsize=(12,6),sharex=True)
for ax,v,label,c in zip(axs,[mean_a,terms,np.array(mut)],['Mean attention over 3 heads','Exact direct projected term','Output change: replace residue by A'],COLORS):ax.plot(np.arange(1,L+1),v,c=c);ax.axvline(q+1,c='gray',ls=':');ax.set(ylabel=label)
axs[-1].set(xlabel='HBB residue position (1-based)');save(fig,root,'attention-audit')
fig,axs=plt.subplots(1,2,figsize=(11,4));axs[0].scatter(mean_a,abs(terms),c=np.arange(L),cmap='viridis',s=15);axs[0].set(xlabel='Mean attention weight',ylabel='Absolute direct term');axs[1].scatter(abs(terms),abs(np.array(mut)),c=np.arange(L),cmap='viridis',s=15);axs[1].set(xlabel='Absolute direct term',ylabel='Absolute alanine-replacement effect');save(fig,root,'attention-perturbations')
record(root,{'sequence':record_seq.id,'length':L,'query_position_one_based':q+1,'output':output,'reconstructed':reconstructed,'attention_vs_abs_term_spearman':float(spearmanr(mean_a,abs(terms)).statistic),'abs_term_vs_abs_mutation_spearman':float(spearmanr(abs(terms),abs(np.array(mut))).statistic),'top_attention_position':int(mean_a.argmax()+1),'top_abs_term_position':int(abs(terms).argmax()+1),'top_abs_mutation_position':int(abs(np.array(mut)).argmax()+1)},'Real HBB sequence; untrained diagnostic multi-head attention block and fixed random readout; not biological residue importance',[source])
