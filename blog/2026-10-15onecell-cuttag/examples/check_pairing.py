"""Synthetic pairing/QC exercise. Not the paper's data or thresholds."""
import json

def unique_index(rows):
    result={}
    for row in rows:
        key=(row['library'],row['barcode'])
        if key in result: raise ValueError(f'Duplicate key: {key}')
        result[key]=row
    return result

rna=unique_index([
 {'library':'L1','barcode':'BC01','genes':1000},
 {'library':'L1','barcode':'BC02','genes':100},
 {'library':'L1','barcode':'BC03','genes':800},
 {'library':'L2','barcode':'BC01','genes':900},
 {'library':'L2','barcode':'BC02','genes':600},
])
chromatin=unique_index([
 {'library':'L1','barcode':'BC01','fragments':500,'frip':0.4},
 {'library':'L1','barcode':'BC02','fragments':300,'frip':0.3},
 {'library':'L2','barcode':'BC01','fragments':400,'frip':0.35},
 {'library':'L2','barcode':'BC03','fragments':350,'frip':0.3},
])
shared=sorted(rna.keys() & chromatin.keys())
# Arbitrary thresholds for this exercise, not recommendations for OneCell.
kept=[k for k in shared if rna[k]['genes']>=300
      and chromatin[k]['fragments']>=100 and chromatin[k]['frip']>=0.2]
assert len(shared)==3 and len(kept)==2
assert ('L1','BC01') in kept and ('L2','BC01') in kept
try:
 unique_index([{'library':'L1','barcode':'BC01'}]*2)
except ValueError:
 pass
else:
 raise AssertionError('Duplicate-key check failed')
if __name__=='__main__':
 print(json.dumps({'rna_cells':len(rna),'chromatin_cells':len(chromatin),
 'matched_cells':len(shared),'both_qc_pass':len(kept),
 'rna_only':len(rna.keys()-chromatin.keys()),
 'chromatin_only':len(chromatin.keys()-rna.keys()),
 'kept_keys':kept,'status':'Synthetic pairing and duplicate checks passed'},indent=2))
