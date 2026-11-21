#!/usr/bin/env python3
"""Reconstruct literal dyadic Gaussian Cartan matrices with a proved CRT bound."""
import argparse
from collections import Counter
from ctypes import CDLL,c_void_p,c_long
from itertools import product
import json
from math import prod,isqrt
from pathlib import Path
import struct

import numpy as np

from run_g27_cartan_stonkbot import publish
from stage_frozen_timelike_literal_cartan import EXACT_REPLAY_PRIMES,matrices,spin_cartan
from verify_descendant_prolongation_certificate import sha

D=8*16**3


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def sub(a,b):
    return a[0]-b[0],a[1]-b[1]


def div(a,b):
    x,y=mul(a,(b[0],-b[1]))
    d=b[0]**2+b[1]**2
    assert d and x%d==y%d==0
    return x//d,y//d


def gaussian_rank(M):
    A=[list(map(tuple,r)) for r in M]
    r=0
    previous=(1,0)
    pivots=[]
    for j in range(len(A[0])):
        k=next((s for s in range(r,len(A)) if any(A[s][j])),None)
        if k is None:continue
        A[r],A[k]=A[k],A[r]
        u=A[r][j]
        for s in range(r+1,len(A)):
            v=A[s][j]
            for l in range(j+1,len(A[0])):
                A[s][l]=div(sub(mul(u,A[s][l]),mul(v,A[r][l])),previous)
            A[s][j]=(0,0)
        previous=u
        pivots.append((j,u))
        r+=1
        if r==len(A):break
    return r,pivots


def gaussian_rank_native(M,library):
    lib=CDLL(str(library)).frozen_timelike_gaussian_rank
    lib.argtypes=(c_void_p,c_long,c_long);lib.restype=c_long
    A=np.ascontiguousarray(M,dtype=np.int64)
    assert A.ndim==3 and A.shape[2]==2
    k=lib(A.ctypes.data,A.shape[0],A.shape[1])
    assert 0<=k<=min(A.shape[:2])
    return k


def exact_real_phase(M):
    """Find row and column Gaussian-unit phases that make every cell real."""
    A=np.asarray(M,dtype=np.int64)
    h,n,_=A.shape
    re,im=A[:,:,0],A[:,:,1]
    if np.any((re!=0)&(im!=0)):
        return None
    x,y=np.nonzero(np.any(A!=0,axis=2))
    adj=[[] for _ in range(h+n)]
    for a,b in zip(x.tolist(),y.tolist(),strict=True):
        s=int(im[a,b]!=0)
        adj[a].append((h+b,s));adj[h+b].append((a,s))
    phases=[-1]*(h+n)
    for st in range(h+n):
        if phases[st]>=0:continue
        phases[st]=0
        stack=[st]
        while stack:
            j=stack.pop()
            for k,s in adj[j]:
                p=phases[j]^s
                if phases[k]<0:
                    phases[k]=p;stack.append(k)
                elif phases[k]!=p:
                    return None
    t=np.asarray(phases[:h],dtype=np.int64)[:,None]+np.asarray(phases[h:],dtype=np.int64)
    assert np.all((t[re!=0]&1)==0) and np.all((t[im!=0]&1)==1)
    R=np.ascontiguousarray(np.where(t==0,re,np.where(t==2,-re,-im)),dtype=np.int64)
    return R,phases[:h],phases[h:]


def real_rank_native(R,library):
    lib=CDLL(str(library)).frozen_timelike_integer_rank
    lib.argtypes=(c_void_p,c_long,c_long);lib.restype=c_long
    R=np.ascontiguousarray(R,dtype=np.int64)
    assert R.ndim==2
    k=lib(R.ctypes.data,*R.shape)
    assert 0<=k<=min(R.shape)
    return k


def exact_spin_basis(g):
    # Products here have five factors with Gaussian unit entries. All the
    # small Gaussian integers in the product and the exact division replay
    # lie within the exact representable range of complex128.
    R=[g[i]@g[i+1] for i in range(1,11,2)]
    X={}
    for w in product((-1,1),repeat=5):
        A=np.eye(32,dtype=np.complex128)
        for a,r in zip(w,R,strict=True):
            A=A-a*1j*r@A
        assert np.max(np.abs(A))<=32
        j=int(np.flatnonzero(np.any(A,axis=0))[0])
        v=A[:,j]; c=v[np.flatnonzero(v)[0]]
        s=np.rint((v/c).real)+1j*np.rint((v/c).imag)
        assert np.array_equal(s*c,v)
        assert np.count_nonzero(s)==16 and set(s)<=set((0,1,-1,1j,-1j))
        X[w]=s
    for w,v in X.items():
        assert v@X[tuple(-t for t in w)]==16
    return X


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','replays','output'):a.add_argument(k,type=Path)
    a.add_argument('--expected-cases',type=int,default=3)
    a.add_argument('--flint',type=Path)
    a.add_argument('--typed-scale',action='store_true')
    a.add_argument('--real-phase',action='store_true')
    z=a.parse_args()
    d=z.results/'physical-fk-pure-primitive-source-20261119'
    wf=d/'strict-A3-formal-plan.bin'
    sf=d/'null-clifford-section-complete-fixture.json'
    cl=json.loads(sf.read_bytes())
    g=matrices(cl['gamma_columns'])
    spin=exact_spin_basis(g)
    W=Counter()
    for _,kind,*_,v in struct.iter_unpack('<7i',wf.read_bytes()[12:]):W[kind]+=abs(v)
    # Each raw derivative has l1-operator norm <=32, every quadratic word
    # sums 32 products, and each input H slot has spinor l1 norm <=64.
    # Coefficientwise target duals have modulus <=1, and D clears their
    # denominators (at most 2^3 * 16^3). Momentum terms use 2*(i/2)=i.
    B=D*(2*W[0]*64*32*32**3+W[1]*64*32+(11 if z.typed_scale else 2)*W[2]*32**3+2**20)
    mod=prod(EXACT_REPLAY_PRIMES)
    assert mod>2*B
    all_cases={}
    bound_files={}
    for p in EXACT_REPLAY_PRIMES:
        assert p%4==1 and all(p%k for k in range(2,isqrt(p)+1))
        roots=[]
        Ms=[]
        for u in ('pos','neg'):
            base=z.replays/f'{p}-{u}'
            f=base/'stage.json'
            Z=json.loads(f.read_bytes())
            assert Z['prime']==p and len(Z['blocks'])==z.expected_cases
            assert bool(Z.get('scale_bank_uses_typed_metric_normalization'))==z.typed_scale
            assert Z['inputs']['clifford']==sha(sf) and Z['inputs']['plan']==sha(wf)
            I=Z['imaginary_unit']
            roots.append(I)
            bound_files[f'{p}-{u}/stage.json']=sha(f)
            s,_,_=spin_cartan(g,p,I)
            for w,r in spin.items():
                assert np.array_equal(s[w],(r.real.astype(np.int64)+I*r.imag.astype(np.int64))%p)
            M={}
            for q in Z['blocks']:
                w=tuple(q['doubled_weight'])
                f=base/q['file']
                assert sha(f)==q['sha256'] and q['all_nonzero_Cartan_outputs_resolved']
                bound_files[f'{p}-{u}/{q["file"]}']=sha(f)
                qv=np.fromfile(f,dtype='<u2').astype(np.int64).reshape(q['rows'],q['columns'])
                M[w]=(q,qv)
            Ms.append(M)
        assert sum(roots)==p and Ms[0].keys()==Ms[1].keys()
        for w,(q,A) in Ms[0].items():
            B0=Ms[1][w][1]
            real=(D*pow(2,-1,p)*(A+B0))%p
            imag=(D*pow(2*roots[0],-1,p)*(A-B0))%p
            all_cases.setdefault(w,[]).append((p,roots[0],q,real,imag))
    crt={p:(mod//p)*pow(mod//p,-1,p) for p in EXACT_REPLAY_PRIMES}
    def lift(rs):
        a=sum(int(v)*crt[p] for p,v in rs)%mod
        a=a-mod if 2*a>mod else a
        assert abs(a)<=B
        return a
    out=[]
    for w,tar in sorted(all_cases.items()):
        q=tar[0][2]
        rows=[]
        for j in range(q['rows']):
            r=[]
            for k in range(q['columns']):
                y=tuple(lift([(p,uv[j,k]) for p,_,_,*ri in tar for uv in [ri[ab]]]) for ab in (0,1))
                r.append(y)
            rows.append(r)
        reduc=exact_real_phase(rows) if z.real_phase else None
        phase={}
        if z.flint and reduc is not None:
            R,row,col=reduc
            print(w,'reconstructed, reduced to real before exact FLINT',flush=True)
            rank=real_rank_native(R,z.flint);h=real_rank_native(R[:q['metric_rows']],z.flint)
            minor=None
            phase={'row_realifying_i_exponents':row,'column_realifying_i_exponents':col}
        elif z.flint:
            print(w,'reconstructed, running exact FLINT',flush=True)
            rank=gaussian_rank_native(rows,z.flint);h=gaussian_rank_native(rows[:q['metric_rows']],z.flint)
            minor=None
        else:
            rank,minor=gaussian_rank(rows)
            h,_=gaussian_rank(rows[:q['metric_rows']])
        r={'doubled_weight':w,'rows':q['rows'],'columns':q['columns'],
                    'metric_rows':q['metric_rows'],'exact_metric_rank':h,'exact_joint_rank':rank,
                    'nonzero_fraction_free_pivots':minor,'D_times_joint_Gaussian_matrix':rows,**phase}
        if w==(10,2,0,0,0):
            assert len(rows)==6 and h==rank==4
            relation=[-49992]*4+[0]
            assert all(tuple(sum(relation[j]*rows[j][k][a] for j in range(5)) for a in (0,1))==rows[5][k]
                       for k in range(q['columns']))
            r['literal_A3_row_as_exact_linear_combination_of_metric_rows']=relation
        out.append(r)
        print(w,rank,h,flush=True)
    publish(z.output,{'schema':'11d-frozen-timelike-exact-Gaussian-dyadic-Cartan-v1',
                      'scale_D':D,'coefficient_bound':B,'CRT_modulus':mod,'primes':EXACT_REPLAY_PRIMES,
                      'independent_imaginary_embeddings_replayed':2,
                      'scale_bank_uses_typed_metric_normalization':z.typed_scale,
                      'exact_elimination':('FLINT rational rank after Gaussian phase stripping or restriction of scalars'
                                           if z.flint else 'Gaussian integer Bareiss'),
                      'rank_library_sha256':sha(z.flint) if z.flint else None,
                      'input_plan_sha256':sha(wf),'inputs':bound_files,'blocks':out})


if __name__=='__main__':
    main()
