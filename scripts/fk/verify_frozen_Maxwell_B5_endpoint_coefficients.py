#!/usr/bin/env python3
"""Exact integer replay of the H19 endpoint across all 56 literal slots."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np


def sh(a):
    h=sha256()
    with a.open('rb') as f:
        while b:=f.read(1<<20):h.update(b)
    return h.hexdigest()


def gprod(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def rational_column(a,b,d):
    return Q(a,d),Q(b,d)


def as_gauss(z):
    return tuple(map(int,z))


def wedges3(S,tri,op):
    x,y=np.zeros(len(tri),dtype=np.int64),np.zeros(len(tri),dtype=np.int64)
    for L in permutations(op):
        s=(-1)**sum(u>v for j,u in enumerate(L) for v in L[j+1:])
        a,b,c=[S[v,tri[:,k]].T for k,v in enumerate(L)]
        ar=a[0]*b[0]-a[1]*b[1]; ai=a[0]*b[1]+a[1]*b[0]
        x+=s*(ar*c[0]-ai*c[1]);y+=s*(ar*c[1]+ai*c[0])
    return x,y


def norm_eval(a,p,i):
    return (a[0].numerator*pow(a[0].denominator,-1,p)+
            i*a[1].numerator*pow(a[1].denominator,-1,p))%p


def run(stage, bank, weights, endpoint, upstream, out, grade=19):
    a=np.load(stage/'stage.npz')
    w=np.load(weights)
    e=json.loads((endpoint/'endpoint.json').read_text())
    cov=json.loads(upstream.read_text())
    assert cov['input_sha256']['weights']==sh(weights)
    assert cov['input_sha256']['stage']==sh(stage/'manifest.json')
    assert cov['input_sha256']['endpoint']==sh(endpoint/'endpoint.json')
    assert cov['input_sha256']['routes']==sh(endpoint/'A3-routes.bin')
    lo,hi=next(q['range'] for q in e['cases'] if q['source_exterior_degree']==grade and not q['scalar'])
    A=np.fromfile(endpoint/'source-keys.u32',dtype='<u4').reshape(-1,3)[lo:hi]
    t=np.fromfile(endpoint/'A3-routes.bin',dtype='<i4').reshape(-1,3)
    t=t[(lo<=t[:,1])&(t[:,1]<hi)]
    assert len(t)==56
    B=a['B'].astype(np.int64)
    assert not B[:,:,0].any() and set(np.unique(B[:,:,1]))=={-4096,0,4096}
    B=B[:,:,1]
    S=a['S_inv'].astype(np.int64);H=a['H'].astype(np.int64)
    V=w['V3I'][e['A3_Cartan_form_row']].astype(np.int64)
    d=int(a['div'])**3*int(w['V3I_div'])
    faces=np.flatnonzero(V.any(axis=1))
    tri=np.asarray(list(combinations(range(32),3)),dtype=np.intp)
    tids={tuple(r):i for i,r in enumerate(tri)}
    cube=np.memmap(bank/'cube-raw.i16',dtype='<i2',mode='r',shape=(165,320,len(tri)))
    root=e['bottom_PBW_word_mask']
    W={}
    slots={}
    bound=0
    for op,j,ph in t:
        op,j,ph=int(op),int(j),int(ph)
        j-=lo
        mask,h,k=map(int,A[j])
        assert k==0 and mask.bit_count()==grade
        cc=1
        if grade==19:
            assert mask&root==root
            # Each of the three operations must contract, and each removed
            # Cartan slot has a unique complementary operation.
            removed=[r for r in range(32) if (mask^root)>>r&1]
            q=[]
            for r in removed:
                z=np.flatnonzero(B[:,r])
                assert len(z)==1
                q.append(int(z[0]))
            ops=tuple(sorted(q))
            for opid in reversed(ops):
                z=[k for k in removed if B[opid,k]]
                assert len(z)==1
                r=z[0];b=1<<r
                cc*=int(B[opid,r])*(-1)**((mask&(b-1)).bit_count())
                mask^=b
            assert abs(ph)==4 and cc==(1 if ph>0 else -1)*4096**3
        else:
            assert grade==13 and mask&root==mask
            ops=tuple(r for r in range(32) if (root^mask)>>r&1)
            for r in reversed(ops):
                b=1<<r
                cc*=(-1)**((mask&(b-1)).bit_count())
                mask|=b
            assert abs(ph)==1 and cc==ph
        assert mask==root and len(set(ops))==3 and op==h*len(tri)+tids[ops]
        if ops not in W:W[ops]=wedges3(S,tri,ops)
        wr,wi=W[ops]
        # A conservative dot bound before multiplying by exact frame/form
        # factors in Python. Products and additions here are signed 64 bit.
        z=32768*max(int(np.abs(wr).sum()),int(np.abs(wi).sum()))
        bound=max(bound,z)
        assert 0<=z<2**62
        hs=np.flatnonzero(H[:,h].any(axis=1))
        val=(0,0)
        for m in faces:
            rows=cube[m,hs].astype(np.int64)
            r,i=rows@wr,rows@wi
            for v,x,y in zip(hs,r,i,strict=True):
                u=gprod(gprod(as_gauss(V[m]),as_gauss(H[v,h])),(int(x),int(y)))
                val=val[0]+u[0],val[1]+u[1]
        # i^3 = -i for contractions; pure wedge carries no phase.
        vr,vi=(val[1],-val[0]) if grade==19 else val
        slots[j]=rational_column(cc*vr,cc*vi,d)
    assert len(slots)==56
    for c in cov['cases']:
        p,i=c['prime'],c['i_residue']
        assert [norm_eval(slots[j],p,i) for j in range(56)]==c[f'H{grade}_literal_endpoint_coefficients']
    out.write_text(json.dumps(dict(schema=f'11d-frozen-Maxwell-H{grade}-endpoint-exact-literal-covector-v1',
        exact_coefficients=[list(map(str,slots[j])) for j in range(56)],
        raw_cube_sha256=sh(bank/'cube-raw.i16'),primes_and_embeddings_matched=3,
        all_56_route_indices_and_signs_independently_replayed=True,
        integer_dot_absolute_bound=bound,rotation_not_applied=True),indent=2,sort_keys=True)+'\n')
    print('verified all 56 exact endpoint coordinates in three GPU reductions',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('stage','bank','weights','endpoint','upstream','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--grade',choices=(13,19),default=19,type=int)
    a=p.parse_args()
    run(a.stage,a.bank,a.weights,a.endpoint,a.upstream,a.out,a.grade)
