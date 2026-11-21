#!/usr/bin/env python3
"""Independent Cartesian Spin(9) checks for the physical normal source seeds."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from verify_frozen_physical_A3_socle_head import paths,physical_fields
from stage_frozen_Maxwell_top_intertwiners import gamma_matrices
from evaluate_frozen_null_next_frame_potentials import action


def mask(x):return sum(1<<v for v in x)


def sign(m,a):return (-1)**((m&((1<<a)-1)).bit_count())


def run(root,out):
    files=paths(root);data={k:json.loads(p.read_text()) for k,p in files.items()}
    h,A,V=physical_fields(files,data)
    den=lcm(*(Fraction(z).denominator for B in (h,A,V) for a in B for c in a.values() for z in c))
    def val(c):return complex(int(den*c[0]),int(den*c[1]))
    # Store ordered tensor components, not the symmetric exterior signs.
    Hv={(f,a,b):val(z) for f,w in enumerate(h) for (a,b),z in w.items()}
    Aa={(f,m):val(z) for f,w in enumerate(A) for m,z in w.items()}
    Pv={(f,j//32+1,j%32):val(z) for f,w in enumerate(V) for j,z in w.items()}
    for (f,a,b),z in list(Hv.items()):Hv[f,b,a]=z
    G=gamma_matrices(data['clifford']).real.astype(np.int64)
    assert all(np.array_equal(g,g.T) for g in G[2:])
    results=[]
    for a,b in combinations(range(2,11),2):
        S=G[a]@G[b]
        assert np.array_equal(S,-S.T) and not (S[:16,16:].any() or S[16:,:16].any())
        # Twice the rotation action on H, for the spin operator S.
        act=[]
        for i,j in np.argwhere(np.triu(S[:16,:16],1)):
            dst,re,im=action((int(i),int(j)))
            act.append((dst,S[i,j]*(re+1j*im)))
        L={a:(b,-4),b:(a,4)}
        def base(values):
            m=defaultdict(complex)
            for (f,*k),z in values.items():
                for dst,s in act:m[int(dst[f]),*k]+=s[f]*z
            return m
        H=base(Hv);C=base(Aa);P=base(Pv)
        for (f,i,j),z in Hv.items():
            if i in L:
                u,v=L[i]; H[f,u,j]+=z*v
            if j in L:
                u,v=L[j]; H[f,i,u]+=z*v
        for (f,m),z in Aa.items():
            for i,(j,c) in L.items():
                if m>>i&1 and not m>>j&1:
                    k=m^(1<<i);C[f,k|(1<<j)]+=z*c*sign(m,i)*sign(k,j)
        for (f,i,j),z in Pv.items():
            if i in L:
                u,v=L[i];P[f,u,j]+=z*v
            for u in np.flatnonzero(S[:,j]):
                P[f,i,int(u)]+=z*2*int(S[u,j])
        r=[sum(bool(z) for z in v.values()) for v in (H,C,P)]
        assert r==[0,0,0],(a,b,r)
        results.append(dict(rotation=[a,b],metric=len(H),fourform=len(C),rarita=len(P)))
    d=dict(schema='11d-selected-physical-Spin9-Cartesian-check-v1',rotations=results,
        input_sha256={k:sha256(p.read_bytes()).hexdigest() for k,p in files.items()},common_input_denominator=den)
    out.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print('all',len(results),'transverse rotations checked',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','out'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
