#!/usr/bin/env python3
"""Independent raw B4 type768 weight-space count for N9 correction."""
from __future__ import annotations
import hashlib,itertools,json
from collections import Counter
from pathlib import Path
import p06_grade24_h3_type768_highest_gate as spin
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'docs/11d-offshell-work/P06/actual-image-selector-grade14-h10-n9-weight-character-independent-audit.json'
TARGET=(3,3,3,1)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def shape_weight(kind,shape):
    out=(0,0,0,0)
    for x in (shape[:1] if kind=='128' else shape):out=add(out,spin.vw(x))
    if kind=='128':out=add(out,spin.sw(shape[1]))
    return out
def counts(n):
    radial=Counter()
    for word in itertools.combinations(range(16),n):
        value=(0,0,0,0)
        for x in word:value=add(value,spin.sw(x))
        radial[value]+=1
    shapes={'44':list(itertools.combinations_with_replacement(range(9),2)),
            '84':list(itertools.combinations(range(9),3)),
            '128':list(itertools.product(range(9),range(16)))}
    out=[]
    for left,right in (('44','44'),('44','84'),('84','44'),('84','84'),('128','128')):
        lc=Counter(shape_weight(left,x) for x in shapes[left]);rc=Counter(shape_weight(right,x) for x in shapes[right])
        total=0
        for l,a in lc.items():
            for r,b in rc.items():total+=a*b*radial[tuple(TARGET[i]-l[i]-r[i] for i in range(4))]
        out.append(total)
    return out,len(radial)
def main():
    n7,w7=counts(7);n9,w9=counts(9)
    assert n7==n9==[24770,47835,47835,91077,266226]
    assert sum(n9)==477743 and w7==w9==768
    receipt={'schema':'p06-grade14-h10-n9-weight-character-independent-audit-v1','passed':True,
             'sector_counts':n9,'total_raw_target_weight_columns':sum(n9),
             'radical_weight_count':w9,'n7_n9_weight_symmetry_checked':True,
             'scope':'Independent raw tensor target-weight dimension for the N9 h9 correction. This is no C_sigma, O-lattice, Fhat row, or selector test.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())
if __name__=='__main__':main()
