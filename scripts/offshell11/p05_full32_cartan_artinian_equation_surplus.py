#!/usr/bin/env python3
"""Check the socle of the archived Artinian section and the resulting dual rank budget."""
from collections import defaultdict
from hashlib import sha256
import json
import subprocess

import p05_full32_cartan_artinian_null_exhaustion as prior

receipt = prior.ROOT / 'docs/11d-offshell-work/P05/p05_full32_cartan_artinian_null_exhaustion-20261203.json'
blob = receipt.read_bytes()
digest = sha256(blob).hexdigest()
assert digest == 'b00814697d62a4d8ca8acc71121b637d29894bca740450dc447ad4f5167c99e0'
checks = []
for run in json.loads(blob)['checks']:
    x = [f'x({i+1})' for i in range(16)]
    a = ['('+'+'.join(f'{c}*{x[j]}' for j,c in row)+')' for row in run['graph']]+x
    q = defaultdict(list)
    for (i,j,r),words in prior.gram.load_gamma().items():
        if r in (1,2):
            for word,c in words.items(): q[word].append(f'{c}*{a[i]}*{a[j]}')
    assert len(q)==66
    query = 'LIB "elim.lib";ring R=%d,(x(1..16)),dp;ideal I='%run['prime'] + ',\n'.join('+'.join(v) for v in q.values()) + ';\n'
    query += 'ideal G=std(I);ideal S=std(quotient(G,maxideal(1)));print(vdim(G));print(vdim(S));print(hilb(G,2));quit;\n'
    data = subprocess.check_output(['Singular','-q'],input=query,text=True).splitlines()
    assert data==['286','285',','.join(map(str,prior.H+[0]))], data
    checks.append(dict(prime=run['prime'],quotient_length=286,colon_quotient_length=285,socle_dimension=1,
                       query_sha256=sha256(query.encode()).hexdigest()))
    assert run['ranks']==[3840,14002]
# The gamma matrices have no common kernel: g_0 + g_15 squares to a nonzero scalar.
for u in range(256):
    col=defaultdict(int)
    for i in (0,15):
        for v,c in prior.pc.g(i,u).items():
            for j in (0,15):
                for w,s in prior.pc.g(j,v).items(): col[w]+=c*s
    assert dict(col)=={u:-2}
r=[256,3840,14002,14002,3840,256]
h=[256*n-a-b for n,a,b in zip(prior.H,[0]+r,r+[0])]
assert h==[0,0,78,668,78,0,0]
euler=sum((-1)**j*a*65536 for j,a in enumerate(prior.H))
assert euler==-131072
print(json.dumps(dict(null_rank_premise=digest,socle=checks,ranks_by_frobenius_duality=r,
                      reduced_null_h=h,full_euler=euler,null_H4_J_excess=(h[3]-78)*256,
                      null_H4_J=(h[3]-78+1)*256,nonnull_H4_J=-euler),indent=2))
