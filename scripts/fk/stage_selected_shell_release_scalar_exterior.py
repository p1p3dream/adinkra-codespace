#!/usr/bin/env python3
"""Bound the momentum-origin spinor tail using antisymmetric derivative slots."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
from stage_selected_shell_right_presentation import choices,masks,plus,gauss,D,N


def stage(fixture,out,p,i):
    assert i*i%p==p-1
    raw=json.loads(fixture.read_text())
    sw,vw,_,_,S,V,_=action_basis(raw)
    E=gamma_matrices(raw)*np.array([-1]+[1]*10)[:,None,None]
    C=np.zeros((D,D),dtype=np.int64)
    for j,(k,c) in enumerate(raw['C_inverse_columns']):C[k,j]=-c
    metric=V.T@np.diag([-1]+[1]*10)@V
    VI=metric/np.sum(metric*metric,axis=1)[:,None]
    assert np.array_equal(metric@VI,np.eye(N))
    gamma=np.einsum('ab,aij->bij',V@VI,E)
    weights=[]
    eq=[]
    for h in choices(4):
        vv=masks(h)
        # Antisymmetrization is essential for the (+,-) pair in a Witt plane.
        from itertools import permutations
        X=np.zeros((D,D),dtype=np.complex128)
        for seq in permutations(vv):
            sign=(-1)**sum(a>b for a,b in combinations(seq,2))
            mat=np.eye(D,dtype=np.complex128)
            for k in seq:mat=mat@gamma[k]
            X+=sign*mat
        z=gauss(S.T@C@X@S,p,i)
        w=(0,)*5
        for k in vv:w=plus(w,vw[k])
        assert np.array_equal(z.T,(-z)%p)
        assert all(plus(sw[a],sw[b])==w for a,b in np.argwhere(z!=0))
        eq.append(z);weights.append(w)
    eq=np.asarray(eq)
    assert len(eq)==330
    routes={(a,b):tuple((int(h),int(eq[h,a,b])) for h in np.flatnonzero(eq[:,a,b]))
           for a,b in combinations(range(D),2)}
    dom=lambda w:tuple(sorted(map(abs,w),reverse=True))
    for degree in (3,4):
        outer=out/f'degree-{degree}';outer.mkdir(parents=True,exist_ok=True)
        cols=defaultdict(list)
        for w in combinations(range(D),degree):
            wt=(0,)*5
            for x in w:wt=plus(wt,sw[x])
            cols[wt].append(w)
        count=defaultdict(int)
        for w,Q in cols.items():
            assert len(Q)==len(cols[dom(w)])
            count[dom(w)]+=1
        jobs=[]
        for w in sorted(count):
            Q=cols[w]; parts=[]
            for t in Q:
                a={}
                for j,k in combinations(range(degree),2):
                    other=tuple(x for s,x in enumerate(t) if s not in (j,k))
                    sign=(-1)**(j+k-1)
                    for u,v in routes[t[j],t[k]]:
                        a[(u,*other)]=sign*v%p
                parts.append(a)
            rows=sorted(set().union(*(c.keys() for c in parts)))
            if not rows:
                jobs.append(dict(weight=w,orbit=count[w],columns=len(Q),rows=0))
                continue
            idx={k:j for j,k in enumerate(rows)}
            f=outer/('block-%03d.coo'%len(jobs))
            with f.open('wb') as stream:
                stream.write(struct.pack('<8sQ',b'FKRCOO01',sum(map(len,parts))))
                for j,c in enumerate(parts):
                    keys=sorted(((j*len(rows)+idx[k])<<16)|v for k,v in c.items())
                    np.asarray(keys,dtype='<u8').tofile(stream)
            jobs.append(dict(weight=w,orbit=count[w],columns=len(Q),rows=len(rows),
                        operand=f.name,operand_sha256=sha256(f.read_bytes()).hexdigest()))
        print('degree',degree,'blocks',len(jobs),'max rows/columns',max((x['rows'],x['columns']) for x in jobs),flush=True)
        meta=dict(schema='11d-selected-relax-S0-antisymmetric-origin-tail-v1',
                  fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),prime=p,imag=i,
                  exterior_degree=degree,jobs=jobs,
                  total_columns=sum(j['columns']*j['orbit'] for j in jobs))
        (outer/'stage.json').write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('fixture',type=Path);a.add_argument('out',type=Path)
    a.add_argument('--p',type=int,default=257);a.add_argument('--i',type=int,default=16)
    stage(**vars(a.parse_args()))
