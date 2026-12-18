import torch,math
from Bio import SeqIO
AA='ACDEFGHIKLMNPQRSTVWY'
def load_sequences(path):return [r for r in SeqIO.parse(path,'fasta') if 130<=len(r.seq)<=170 and set(str(r.seq))<=set(AA)]
def encode(records,pad,embedding):
 ids=torch.zeros((len(records),pad),dtype=torch.long);mask=torch.ones_like(ids,dtype=torch.bool)
 for i,r in enumerate(records):
  seq=str(r.seq);ids[i,:len(seq)]=torch.tensor([AA.index(a)+1 for a in seq]);mask[i,:len(seq)]=False
 v=embedding(ids);position=torch.arange(pad,dtype=torch.float64)[:,None];freq=torch.exp(torch.arange(0,24,2,dtype=torch.float64)*(-math.log(10000)/24));pe=torch.zeros(pad,24);pe[:,0::2]=torch.sin(position*freq);pe[:,1::2]=torch.cos(position*freq);return v+pe,mask
