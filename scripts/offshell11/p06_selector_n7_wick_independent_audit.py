#!/usr/bin/env python3
"""Independent Chevalley W7 recurrence and 7! antisymmetry controls."""
from __future__ import annotations
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path
from p06_grade14_h8_n7_weight_rows_independent_audit import wick
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'docs/11d-offshell-work/P06/actual-image-selector-n7-wick-independent-audit.json'
WORDS=((0,1,2,3,4,5,6),(0,1,2,3,4,14,15),(0,2,4,6,9,11,15),(1,3,5,7,8,10,14))
STATES=(0,1,2,3,7,15,31,63,85,127,128,170,192,240,254,255)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def direct(word,state):
    acc=defaultdict(int)
    for perm in itertools.permutations(word):
        parity=sum(perm[i]>perm[j] for i in range(7) for j in range(i+1,7))&1
        c=-1 if parity else 1
        t=state
        for a in reversed(perm):
            step,t=split.prime_act(a,t)
            c*=step
            if not c:break
        if c:acc[t]+=c
    assert all(x%5040==0 for x in acc.values())
    return {k:v//5040 for k,v in acc.items() if v}
def main():
    n=nonzero=0
    for word in WORDS:
        for state in STATES:
            a=dict(wick(word,state));b=direct(word,state)
            assert a==b,(word,state,a,b)
            n+=1;nonzero+=bool(a)
    receipt={'schema':'p06-selector-n7-wick-independent-audit-v1','passed':True,
      'direct_5040_permutation_controls':n,'nonzero_controls':nonzero,
      'metric_paired_words':sum(any(a+b==15 for a,b in itertools.combinations(w,2)) for w in WORDS),
      'scope':'Independent Chevalley left-Wick recurrence against direct signed 7! antisymmetry on 64 word/state pairs. This validates selected W7 normalization and metric contractions, not all 11,440 words or selector membership.',
      'input_sha256':{str(Path(split.__file__).relative_to(ROOT)):sha(Path(split.__file__))}}
    assert n==64 and nonzero>0 and receipt['metric_paired_words']>0
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),nonzero)
if __name__=='__main__':main()
