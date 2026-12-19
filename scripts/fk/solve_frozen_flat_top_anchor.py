#!/usr/bin/env python3
"""Reconstruct successive flat-gauge covariant source degrees exactly."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd,lcm
import json
from pathlib import Path
import struct

import numpy as np

from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_anchor_relations import exact_actions, step
from stage_frozen_flat_top_gauge import donor_word_check
from verify_descendant_prolongation_certificate import sha


def run(fixture,where):
    f=where/'layout.json'
    L=json.loads(f.read_bytes())
    G=json.loads((where/'gpu.json').read_bytes())
    assert sha(fixture)==L['clifford_sha256'] and G['layout_sha256']==sha(f)
    cl=json.loads(fixture.read_bytes())
    _,roots=exact_actions(cl,[3,1,0,2,4])
    maximum=L.get('maximum_source_momentum_degree',2)
    if L.get('pbw29_quadratic',False) or L.get('pbw28_quadratic',False):
        from stage_frozen_flat29_quadratic import donor_checks
        checks=donor_checks(cl,L['donor_highest_vector'],maximum,L['donor_lower_powers'])
    elif L.get('pbw30_quadratic',False):
        from stage_frozen_flat30_quadratic import donor_checks
        checks=donor_checks(cl,L['donor_highest_vector'],maximum,L['donor_lower_powers'])
    else:
        checks=donor_word_check(cl,roots,maximum,L.get('spinor',False),L.get('spinor_multiple',False),
                                L.get('spinor_threeform',False))
    assert checks==L['symbolic_donor_root_power_annihilators_checked']
    lower=L.get('donor_lower_roots',[L.get('donor_lower_root',2)])
    lower_powers=L.get('donor_lower_powers',[2 if j in lower else 1 for j in range(len(roots))])
    keys=[];blocks=[];evidence=[]
    for z in sorted(L['leading_source_anchor_cases'],key=lambda u:(u['momentum_degree'],u['scalar'])):
        name=z['name'];d=z['momentum_degree'];scalar=z['scalar']
        c=where/(name+'-coordinates.bin')
        assert sha(c)==z['source_coordinates_sha256']
        K=[tuple(map(int,x)) for x in np.fromfile(c,dtype='<u4').reshape(-1,2)]
        assert len(K)==z['columns']
        R=[]
        for j,(_,E,F) in enumerate(roots):
            for power,action in ((d+1 if j==0 else 1,E),(lower_powers[j],F)):
                rows=defaultdict(dict)
                for a,k in enumerate(K):
                    v={k:1}
                    for _ in range(power):
                        v=step(v,action,scalar)
                        if not v:break
                    for x,b in v.items():
                        rows[x][a]=Q(b)
                R.extend(rows.values()) # the ordinal is first encounter
        k=z['independent_Hom_dimension']
        n,m=len(K),len(R)
        coo=struct.pack('<8sQ',b'FKRCOO01',sum(int(c)%257!=0 for v in R for c in v.values()))
        coo+=np.asarray(sorted(((a*m+i)<<16)|(int(c)%257) for i,r in enumerate(R)
                              for a,c in r.items() if int(c)%257),dtype='<u8').tobytes()
        q=where/z['coo']
        assert coo==q.read_bytes() and sha(q)==z['sha256']
        Qr=G['results'][name]
        assert [Qr[t] for t in ('rows','columns','rank','input_sha256')]==[m,n,n-k,sha(q)]
        rank,free,ans=sparse_eliminate(R,n)
        assert rank==n-k and len(free)==k
        V=[]
        for j in free:
            z0=[r.get(j,Q(0)) for r in ans]
            den=lcm(*(c.denominator for c in z0))
            v=[int(c*den) for c in z0]
            div=gcd(*v)
            v=[a//div for a in v]
            assert all(not sum(t*v[i] for i,t in r.items()) for r in R)
            assert v[j] and all(not v[i] for i in free if i!=j)
            V.append(v)
        A=np.asarray(V,dtype=np.int64).T
        assert A.shape==(n,k)
        keys.extend((m,h,int(scalar)) for m,h in K)
        blocks.append(A)
        evidence.append(dict(case=name,rows=len(R),columns=len(K),rank=rank,exact_basis_columns=k,
                             exact_integer_residuals=len(R)*k,maximum_absolute_integer=int(np.abs(A).max()),
                             coo_sha256=sha(q)))
        print(name, 'exact leading covariants',k,'maximum coefficient',np.abs(A).max(),flush=True)
    X=np.zeros((len(keys),sum(x.shape[1] for x in blocks)),dtype=np.int64)
    i=j=0
    for B in blocks:
        n,k=B.shape
        X[i:i+n,j:j+k]=B
        i+=n;j+=k
    assert X.shape==(sum(b['columns'] for b in L['leading_source_anchor_cases']),
                     L.get('source_anchor_width',21))
    dest=where/'exact-leading-sources.npz'
    np.savez_compressed(dest,source_keys=np.asarray(keys,dtype=np.uint32),X=X)
    out=dict(layout_sha256=sha(f),gpu_sha256=sha(where/'gpu.json'),source_sha256=sha(dest),
             exact_basis_size=X.shape[1],exact_source_rows=X.shape[0],cases=evidence)
    (where/'exact-leading-sources.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('fixture',type=Path)
    a.add_argument('where',type=Path)
    run(**vars(a.parse_args()))
