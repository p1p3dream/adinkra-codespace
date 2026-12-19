#!/usr/bin/env python3
"""Literal exact timelike candidates for the two exceptional S4-only channels."""
import argparse
from collections import defaultdict
from itertools import combinations,permutations
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
from stage_selected_timelike_channel_release import (
    literal,projected,wt_slots,sg,choices,masks,plus,ZERO,
)


def run(fixture,out):
    raw=json.loads(fixture.read_text())
    sw,vw,gu,gw,B=literal(fixture)
    ids,F,_,_,_,_=wt_slots(sw,vw,1,True)
    opp={a:sw.index(tuple(-x for x in sw[a])) for a in range(32)}
    _,_,_,_,S,V,_=action_basis(raw)
    E=gamma_matrices(raw)*np.array([-1]+[1]*10)[:,None,None]
    C=np.zeros((32,32),dtype=np.int64)
    for j,(k,c) in enumerate(raw['C_inverse_columns']):C[k,j]=-c
    metric=V.T@np.diag([-1]+[1]*10)@V
    VI=metric/np.sum(metric*metric,axis=1)[:,None]
    gin=np.einsum('ab,aij->bij',V@VI,E)
    P=projected(sw,vw,gu,gw,(0,1,3,4))
    ext={2:{},14:{}}
    for m in choices(3):
        if m&1:continue
        u=np.zeros((32,32),dtype=np.complex128)
        for z in permutations(masks(m)):
            sg0=(-1)**sum(a>b for a,b in combinations(z,2))
            u+=sg0*gin[z[0]]@gin[z[1]]@gin[z[2]]
        v=S.T@C@u@S
        assert np.array_equal(v,-v.T) and not v.imag.any() and np.array_equal(v,v.round())
        for a,b in combinations(range(16),2):
            q,r=ids[a],ids[b]
            c,d=opp[q],opp[r]
            fx=(1<<a)|(1<<b)
            x=int(v[q,r].real)
            y=int(v[c,d].real)*(-1)**(a+b-1)*int(B[q,c])*int(B[r,d])
            if x:ext[2][m|1,fx]=x
            if y:ext[14][m|1,65535^fx]=y
    actions={}
    for j,a in enumerate(ids):
        actions[a]=(j,True,1)
        actions[opp[a]]=(j,False,int(B[a,opp[a]]))
    checks={}
    payload={}
    for j,L in ext.items():
        assert L
        Z={k:defaultdict(int) for k in (0,1,3,4)}
        for (m,f),c in L.items():
            w=tuple(map(sum,zip(*(vw[a] for a in masks(m)),strict=True)))
            assert plus(w,tuple(map(int,F[f])))==ZERO
            for a,(b,create,factor) in actions.items():
                if bool(f>>b&1)==create:continue
                ff=f^(1<<b)
                for k in Z:
                    for s,z in P[k,m,a]:
                        Z[k][ff,s]+=int(c)*sg(f,b)*factor*z
        q={k:sum(bool(v) for v in y.values()) for k,y in Z.items()}
        assert len(L)==240 and q=={0:1200,1:1200,3:13440,4:0}
        checks[j]=dict(source_terms=len(L),residual_rows=q)
        payload[f'columns_{j}']=np.array([(m,f,c) for (m,f),c in sorted(L.items())],dtype=np.int64)
    out.mkdir(parents=True,exist_ok=True)
    fn=out/'exact-singlets.npz';np.savez_compressed(fn,**payload)
    r=dict(schema='11d-selected-S4-timelike-exact-singlets-v1',
        input_sha256=sha256(fixture.read_bytes()).hexdigest(),looks=checks,witness_payload_sha256=sha256(fn.read_bytes()).hexdigest())
    (out/'exact-singlets.json').write_text(json.dumps(r,sort_keys=True,indent=2)+'\n')
    print(r,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','out'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
