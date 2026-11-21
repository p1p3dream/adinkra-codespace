#!/usr/bin/env python3
"""Replay the 866 literal p^5 H21 entries on the first excluded D25 row."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from verify_frozen_Maxwell_B5_endpoint_coefficients import (
    as_gauss,gprod,norm_eval,sh,wedges3,
)


def sums(a,b):
    return a[0]+b[0],a[1]+b[1]


def deriv(B,W,field,k):
    f,s=divmod(field,32)
    a,j=divmod(k,32)
    V,S,T,Q0=W['V4I'][f],W['SI'][s],W['V3'][:,a],W['SI'][j]
    dst={}
    for i in np.flatnonzero(V.any(axis=1)):
        for t in np.flatnonzero(S.any(axis=1)):
            dst[int(i)*32+int(t)] = gprod(as_gauss(V[i]),as_gauss(S[t]))
    val=(0,0)
    off,rows,rr,ri=(B[k] for k in ('offsets','rows','real','imag'))
    for i in np.flatnonzero(T.any(axis=1)):
        for t in np.flatnonzero(Q0.any(axis=1)):
            co=gprod(as_gauss(T[i]),as_gauss(Q0[t]))
            idx=int(i)*32+int(t)
            for q in range(int(off[idx]),int(off[idx+1])):
                c=dst.get(int(rows[q]))
                if c:
                    val=sums(val,gprod(gprod(co,c),(int(rr[q]),int(ri[q]))))
    den=int(W['V4I_div'])*int(W['SI_div'])**2*int(W['V3_div'])
    return Q(val[0],den),Q(val[1],den)


def run(prior,bank,weights,stage,out):
    S=np.load(stage/'H21-D25-sparse-routes.npz')
    rawcov=stage/'H21-D25-covectors.json'
    G=json.loads(rawcov.read_text())
    assert G['stage_sha256']==sh(stage/'H21-D25-sparse-routes.npz')
    A=np.load(prior/'stage.npz')
    W=np.load(weights)
    B=np.load(prior/'raw-DA3-primitive-curl.npz')
    field=int(S['output_field'])
    triple=np.asarray(list(combinations(range(32),3)),dtype=np.intp)
    Gamma=A['S_inv'].astype(np.int64)
    H=A['H'].astype(np.int64); V=W['V3I'].astype(np.int64)
    cube=np.memmap(bank/'cube-raw.i16',dtype='<i2',mode='r',shape=(165,320,len(triple)))
    coords=S['keys']
    bytr={}
    byform={}
    byder={}
    byop={}
    ans=[(Q(0),Q(0)) for _ in coords]
    den=int(A['div'])**3*int(W['V3I_div'])
    bound=0
    for op,f,inp,slot,sg in S['edges']:
        op,f,inp,slot,sg=map(int,(op,f,inp,slot,sg))
        h,k=divmod(op,len(triple))
        assert h==int(coords[slot,1])
        if inp not in byder:
            byder[inp]=deriv(B,W,field,inp)
        if f not in byform:byform[f]=np.flatnonzero(V[f].any(axis=1))
        if (op,f) not in byop:
            if k not in bytr:
                r,i=wedges3(Gamma,triple,triple[k])
                a=32768*max(int(np.abs(r).sum()),int(np.abs(i).sum()))
                bound=max(bound,a)
                assert a<2**62
                ids=np.flatnonzero(r|i)
                bytr[k]=(ids,r[ids],i[ids])
            ids,wr,wi=bytr[k]
            hs=np.flatnonzero(H[:,h].any(axis=1))
            val=(0,0)
            for j in byform[f]:
                raw=cube[j,hs[:,None],ids[None,:]].astype(np.int64)
                for w,r,i in zip(hs,raw@wr,raw@wi,strict=True):
                    val=sums(val,gprod(gprod(as_gauss(V[f,j]),as_gauss(H[w,h])),(int(r),int(i))))
            byop[op,f]=(Q(val[0],den),Q(val[1],den))
        a,b=gprod(byder[inp],byop[op,f])
        ans[slot]=sums(ans[slot],(a*sg,b*sg))
    for c in G['cases']:
        assert [norm_eval(v,c['prime'],c['i_residue']) for v in ans]==c['coefficients']
    out.write_text(json.dumps(dict(schema='11d-frozen-H21-D25-exact-literal-v1',
        input_sha256=dict(gpu_covectors=sh(rawcov),weights=sh(weights)),
        selected_D25_derivative_entries={k:list(map(str,v)) for k,v in byder.items()},
        coefficients=[list(map(str,v)) for v in ans],integer_dot_absolute_bound=bound,
        full_gpu_covector_reductions_matched=3),indent=2,sort_keys=True)+'\n')
    print('exact D25 literal slots',len(ans),'derivative entries',byder,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','bank','weights','stage','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.prior,a.bank,a.weights,a.stage,a.out)
