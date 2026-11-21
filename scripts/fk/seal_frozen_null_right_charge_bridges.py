#!/usr/bin/env python3
"""Independent exact finite-field lower bounds for the active right-charge bridges."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from seal_frozen_null_top_volume_physical_readout import RANKS
from verify_frozen_physical_A3_socle_head import paths, physical_fields
from verify_descendant_prolongation_certificate import sha


def rref(matrix,p):
    a=matrix.copy()%p
    indices=[]
    for j in range(a.shape[1]):
        i=len(indices)
        nonzero=np.flatnonzero(a[i:,j])
        if not len(nonzero): continue
        u=i+int(nonzero[0])
        if u!=i: a[[i,u]]=a[[u,i]]
        a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
        v=a[:,j].copy();v[i]=0
        a=(a-v[:,None]*a[i])%p
        indices.append(j)
    return a,indices


def kernel(a,p):
    u,rows=rref(a,p)
    cols=sorted(set(range(u.shape[1]))-set(rows))
    v=np.zeros((u.shape[1],len(cols)),dtype=np.int64)
    v[cols,np.arange(len(cols))]=1
    v[rows]=(-u[:len(rows),cols])%p
    assert not (a@v%p).any()
    return v


def body(root,physical,p,i):
    assert i*i%p==p-1
    def mod(q):
        v=Fraction(q)
        return v.numerator*pow(v.denominator,-1,p)%p
    g,ar,ai=action(tuple(range(16)))
    assert np.array_equal(g,np.arange(256))
    phase=(ar+i*ai)%p
    assert np.all(phase!=0)
    def top(fields):
        coords=sorted(set().union(*(d.keys() for d in fields)))
        X=np.zeros((len(coords),256),dtype=np.int64)
        for k,d in enumerate(fields):
            for j,label in enumerate(coords):
                if label in d:
                    r,s=d[label]
                    X[j,k]=(mod(r)+i*mod(s))*phase[k]%p
        return X
    H,M,R=map(top,physical)
    rank=lambda a:len(rref(a,p)[1])
    assert [rank(x) for x in (H,M,R)]==[44,84,128]
    assert rank(np.concatenate((H,M,R)))==RANKS['all']
    only_M=kernel(np.concatenate((H,R)),p)
    only_R=kernel(np.concatenate((H,M)),p)
    assert (rank(M@only_M),rank(R@only_R))==(84,128)
    br=[];me=[];rr=[]
    for a in range(16):
        dest,re,im=action((a,))
        c=(re+i*im)%p
        assert np.all(c*c[dest]%p==1)
        # M_f = |f><w|. Right multiplication changes w by Q^T,
        # so row m of the new coordinate vector comes from row dest[m].
        m=c[:,None]*only_M[dest]%p
        r=c[:,None]*only_R[dest]%p
        assert not (H@m%p).any() and not(M@m%p).any()
        assert not (R@r%p).any()
        br.append(R@m%p); me.append(H@r%p); rr.append(R@r%p)
    perM=[rank(x) for x in br]; perE=[rank(x) for x in me]
    assert perM==[84]*16 and perE==[44]*16
    r,e=rank(np.concatenate(br,axis=1)),rank(np.concatenate(me,axis=1))
    assert (r,e)==(128,44)
    return dict(prime=p,imag=i,single_charge_Maxwell_to_Rarita=perM,
                all_charge_Maxwell_to_Rarita=r,
                single_charge_Rarita_to_Einstein_projection=perE,
                all_charge_Rarita_to_Einstein_projection=e,
                all_wrong_parity_top_rows_zero=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    src=paths(a.results); fields=physical_fields(src,{k:json.loads(f.read_text()) for k,f in src.items()})
    cases=[body(a.results,fields,p,i) for p,i in ((257,16),(257,241),(241,64),(241,177))]
    a.out.write_text(json.dumps(dict(schema='11d-literal-null-right-active-bridges-v1',cases=cases,
        source_sha256={k:sha(f) for k,f in src.items()},
        scope='Fibre rank lower bounds on the normalized selected module. Polynomial right multiplication and Lorentz separation of the top representations are separate proofs.'),indent=2,sort_keys=True)+'\n')
    print([(x['prime'],x['imag'],x['all_charge_Maxwell_to_Rarita'],x['all_charge_Rarita_to_Einstein_projection']) for x in cases],flush=True)
