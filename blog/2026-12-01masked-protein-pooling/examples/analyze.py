from common import *
from protein_encoder import *
import pandas as pd
from torch import nn
root=setup(__file__);torch.set_default_dtype(torch.float64);torch.set_num_threads(1);torch.manual_seed(17);source=root/'examples/hbb.fasta';records=load_sequences(source);query=records[0];L=len(query.seq);embedding=nn.Embedding(21,24,padding_idx=0);layer=nn.TransformerEncoderLayer(24,3,48,dropout=0,batch_first=True).eval();x,mask=encode([query],L,embedding)
with torch.no_grad():base=layer(x,src_key_padding_mask=mask);ref=base.mean(1)
rows=[];vectors=[];hidden={}
for pad in [L,176,224,320,448]:
 v,m=encode([query],pad,embedding)
 with torch.no_grad():
  correct=layer(v,src_key_padding_mask=m);wrong=layer(v)
 for kind,h,pool in [('both_masks',correct,correct[:,:L].mean(1)),('pooling_only',wrong,wrong[:,:L].mean(1)),('attention_only',correct,correct.mean(1)),('neither',wrong,wrong.mean(1))]:
  delta=float(torch.linalg.vector_norm(pool-ref));hd=float((h[:,:L]-base).abs().max());rows.append(dict(padded_length=pad,method=kind,pooled_l2_change=delta,max_valid_state_change=hd));vectors.append({'pad':pad,'method':kind,**{str(j):float(pool[0,j]) for j in range(24)}})
  if pad==448:hidden[kind]=np.array((h[:,:L]-base)[0].tolist())
assert max(r['pooled_l2_change'] for r in rows if r['method']=='both_masks')<1e-12
pd.DataFrame(rows).to_csv(root/'examples/padding-audit.csv',index=False);pd.DataFrame(vectors).to_csv(root/'examples/pooled-vectors.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(11,4))
for kind,c in zip(['both_masks','pooling_only','attention_only','neither'],COLORS):
 t=pd.DataFrame(rows);t=t[t.method==kind];axs[0].plot(t.padded_length,t.pooled_l2_change,'o-',c=c,label=kind)
axs[0].set(xlabel='Padded token length (same protein)',ylabel='Change in pooled vector, L2');axs[0].legend(fontsize=8,frameon=False)
im=axs[1].imshow(hidden['pooling_only'].T,aspect='auto',cmap='coolwarm');fig.colorbar(im,ax=axs[1],label='Hidden-state change');axs[1].set(xlabel='Valid residue position',ylabel='Hidden coordinate',title='Pooling-only mask: upstream states already changed');save(fig,root,'padding-audit')
fig,axs=plt.subplots(1,2,figsize=(11,3.7));q=np.stack([hidden[k].max(1)-hidden[k].min(1) for k in ['both_masks','pooling_only','neither']]);im=axs[0].imshow(q,aspect='auto',cmap='magma');fig.colorbar(im,ax=axs[0],label='Range of coordinate differences');axs[0].set(yticks=range(3),yticklabels=['both masks','pooling only','neither'],xlabel='Valid residue position',title='Range of hidden-state changes per residue')
# Check a real mixed batch, not only artificial padding budgets.
batch=[records[0],max(records,key=lambda r:len(r.seq)),records[1]];v,m=encode(batch,max(len(r.seq) for r in batch),embedding)
with torch.no_grad():h=layer(v,src_key_padding_mask=m);mixed=h[0,:L].mean(0)
axs[1].scatter(np.array(ref[0].tolist()),np.array(mixed.tolist()),c=COLORS[0]);lo=float(ref.min());hi=float(ref.max());axs[1].plot([lo,hi],[lo,hi],':',c='gray');axs[1].set(xlabel='Alone: pooled coordinate',ylabel='Mixed batch: pooled coordinate');save(fig,root,'padding-states')
record(root,{'query':query.id,'length':L,'records':len(records),'mixed_batch_max_difference':float((mixed-ref[0]).abs().max()),'audit':rows},'Real HBB-query sequences; deliberately untrained diagnostic Transformer layer; padding perturbation, not protein representation quality',[source])
