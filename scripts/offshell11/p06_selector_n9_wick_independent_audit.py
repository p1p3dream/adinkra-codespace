#!/usr/bin/env python3
"""Independent Chevalley W9 recurrence and direct 9! controls."""
from __future__ import annotations
import hashlib,itertools,json,math
from collections import defaultdict
from pathlib import Path
from p06_grade14_h10_n9_weight_rows_independent_audit import wick
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P/'actual-image-selector-n9-radial-wedge-audit.json'
OUT=P/'actual-image-selector-n9-wick-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def direct(word,state):
    acc=defaultdict(int)
    for perm in itertools.permutations(word):
        parity=sum(perm[i]>perm[j] for i in range(9) for j in range(i+1,9))&1
        c=-1 if parity else 1;t=state
        for a in reversed(perm):
            step,t=split.prime_act(a,t);c*=step
            if not c:break
        if c:acc[t]+=c
    assert all(v%math.factorial(9)==0 for v in acc.values())
    return {k:v//math.factorial(9) for k,v in acc.items() if v}
def main():
    x=json.loads(PRIMARY.read_text());assert x['passed']
    rows=[]
    for e in x['entries']:
        word=tuple(e['word']);state=e['input_radial_state']
        a=dict(wick(word,state));b=direct(word,state)
        assert a==b==dict(e['nonzero_outputs'])
        rows.append({'word':list(word),'radial_state':state,'exact_action':sorted(a.items())})
    receipt={'schema':'p06-selector-n9-wick-independent-audit-v1','passed':True,
             'direct_9_factorial_checks':len(rows),'entries':rows,
             'scope':'Independent Chevalley left-Wick recurrence agrees with direct signed 9! antisymmetrization on four nonzero metric-paired controls. This validates sampled normalization, not complete N9 correction rows.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,Path(split.__file__))}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
