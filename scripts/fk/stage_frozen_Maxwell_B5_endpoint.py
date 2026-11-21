#!/usr/bin/env python3
"""Stage a one-vector exact B5 extremal projection for the literal H19 endpoint."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_next_recoupled import mask_actions
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices


R = 5
ZERO = (0,)*R
RHO = (9,7,5,3,1)
SIM = tuple(tuple(2 if i==j else -2 if i==j+1 else 0 for i in range(R)) for j in range(R))
WT = (10,2,2,2,0)
ENDPOINT_WT = (2,2,2,-10,0)
FICK = '869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'


def sh(p):
    return sha256(p.read_bytes()).hexdigest()


def plus(w, z):
    return tuple(a+b for a,b in zip(w,z,strict=True))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def coroot(w,a):
    n,d=2*dot(w,a),dot(a,a)
    assert n%d==0
    return n//d


def root_order():
    cur=list(range(R)); signs=[1]*R
    out=[]
    while True:
        for j,a in enumerate(SIM):
            z=tuple(a[cur[i]]*signs[i] for i in range(R))
            if next(x for x in z if x)>0:
                out.append(z)
                if j==R-1:
                    signs[cur.index(j)]*=-1
                else:
                    i,k=cur.index(j),cur.index(j+1)
                    cur[i],cur[k]=cur[k],cur[i]
                break
        else:
            break
    assert len(set(out))==len(out)==25
    position={a:j for j,a in enumerate(out)}
    assert all(plus(a,b) not in position or position[a]<position[plus(a,b)]<position[b]
               for a,b in combinations(out,2))
    return tuple(out)


POS=root_order()


def diag(a):
    return np.diag(np.sum(np.abs(a)**2,axis=0).round().astype(np.int64))


def dual(a):
    return a.conj().T/diag(a).diagonal()[:,None]


def sparse(a):
    return tuple({int(i):Fraction(float(a[i,j].real)) for i in np.flatnonzero(a[:,j])}
                 for j in range(a.shape[1]))


def root_matrices(raw):
    sw,vw,hw,old,S,V,H=action_basis(raw)
    eta=np.array([-1]+[1]*10)
    E=gamma_matrices(raw)*eta[:,None,None]
    I=np.einsum('ab,aij->bij',V,E)
    Sd,Vd=dual(S),dual(V)
    C=np.zeros((32,32),dtype=np.complex128)
    for j,(i,c) in enumerate(raw['C_inverse_columns']):
        C[i,j]=-c
    def h_back(h):
        return np.einsum('ba,ij,ajcn->bicn',Vd[1:,1:],Sd,h[1:]).reshape(320,320)
    def get(M):
        comm=M@E-E@M
        L=np.einsum('aij,bji->ab',E,comm)*eta[:,None]/32
        assert np.array_equal(np.einsum('ab,aij->bij',L,E),comm)
        assert not (M.T@C+C@M).any()
        return (Sd@M@S,Vd@L@V,h_back(
            np.einsum('ab,bjcn->ajcn',L,H)+np.einsum('ij,ajcn->aicn',M,H)))
    matrices=[]
    for a in POS:
        parts=[tuple(t if i==j else 0 for i in range(R)) for j,t in enumerate(a) if t]
        if len(parts)==1:
            parts.append(ZERO)
        x,y=parts
        A=get(I[vw.index(x)]@I[vw.index(y)])
        F0=get(I[vw.index(tuple(-v for v in x))]@I[vw.index(tuple(-v for v in y))])
        Rs=A[0]@F0[0]-F0[0]@A[0]
        j=next(k for k,v in enumerate(Rs.diagonal()) if v)
        scale=coroot(sw[j],a)/Rs[j,j]
        Fs=tuple(x*scale for x in F0)
        for w,e,f in zip((sw,vw,hw),A,Fs,strict=True):
            assert not e.imag.any() and not f.imag.any()
            assert np.array_equal(e@f-f@e,np.diag([coroot(z,a) for z in w]))
            assert all(w[i]==plus(w[j],a) for i,j in np.argwhere(e!=0))
            assert all(w[j]==plus(w[i],a) for i,j in np.argwhere(f!=0))
        if a in SIM:
            for a1,a2 in zip(A,old[SIM.index(a)][1:],strict=True):
                assert sparse(2*a1)==a2
        matrices.append(tuple(tuple(sparse(m) for m in v) for v in (A,Fs)))
    return (sw,vw,hw,S,V,H,E,C),matrices


def mono_columns(a):
    actual=[]
    for k in range(a.shape[1]):
        z=np.flatnonzero(a[:,k])
        assert len(z)==1
        actual.append((int(z[0]),a[z[0],k]))
    assert len({i for i,c in actual})==len(actual)
    return actual


def permutation_sign(seq):
    return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])


def rotor(frame):
    sw,vw,hw,S,V,H,E,C=frame
    cycles=((1,3,5,7),(2,4,6,8))
    L=np.eye(11,dtype=np.int64)
    M=np.eye(32,dtype=np.complex128)
    for cy in cycles:
        for j in cy[1:]:
            M=(E[cy[0]]-E[j])@M
        for a,b in zip(cy,cy[1:]+cy[:1],strict=True):
            L[:,a]=0; L[b,a]=1
    L[[0,2]]*=-1
    M=E[2]@E[0]@M/(8j)
    assert np.array_equal(M@E,np.einsum('ab,aij->bij',L,E)@M)
    assert np.array_equal(M.T@C@M,C)
    assert np.array_equal(M.conj().T@M,np.eye(32))
    sv=mono_columns(dual(S)@M@S); vv=mono_columns(dual(V)@L@V)
    assert [(vv[j][0],int(vv[j][1].real)) for j in (1,3,5,7,8)]==[(3,1),(5,1),(7,1),(2,1),(1,1)]
    return sv,vv


def accum(out,key,c):
    v=out.get(key,0)+c
    if v:
        out[key]=v
    else:
        out.pop(key,None)


def max_power(w,root,limit):
    j=next(i for i,v in enumerate(root) if v)
    assert root[j]==2 and w[j]<=limit
    return (limit-w[j])//2


def polyshell(m):
    x=sorted(m)
    if x.count(0)<2:
        yield tuple(x),1
    else:
        for j in range(1,11,2):
            yield tuple(sorted((*x[2:],j,j+1))),-1


def donor_step(data,root):
    res={}
    for (mask,mon),a in data.items():
        for k,v in mask_actions(mask,root):
            accum(res,(k,mon),a*v)
        for k,i in enumerate(mon):
            for j,c in root[i].items():
                for m,v in polyshell((*mon[:k],j,*mon[k+1:])):
                    accum(res,(mask,m),a*c*v)
    return res


def donor_test(matrices, vv, degree=6, highest=WT):
    form=[vv[j][0] for j in (1,3,5,7)]
    assert permutation_sign(form)==-1
    start={(sum(1<<j for j in form),(vv[8][0],)*degree):Fraction(-1)}
    hist=[]
    z=start
    for a,((_,e,_),(_,f,_)) in reversed(list(zip(POS,matrices,strict=True))):
        zz=z.copy(); acc=1
        y=z
        for k in range(1,max_power(highest,a,2*degree+2)+1):
            y=donor_step(y,e)
            if not y:
                break
            v=y
            for _ in range(k):
                v=donor_step(v,f)
            acc*=-k*(coroot(highest,a)+coroot(RHO,a)+k)
            for j,c in v.items():
                accum(zz,j,c/acc)
        z=zz
        hist.append(len(z))
    assert z
    assert all(not donor_step(z,matrices[POS.index(a)][0][1]) for a in SIM)
    tab=[(m,mon,str(v)) for (m,mon),v in sorted(z.items())]
    original=next(iter(start))
    return dict(support=len(z),initial_coefficient=str(start[original]),
                initial_slot_after_projection=str(z.get(original,0)),
                projected_coordinates=tab,support_after_each_root=hist,
                exact_simple_raising_zero=True)


def fmod(a,p):
    q=Fraction(a)
    return q.numerator*pow(q.denominator,-1,p)%p


def gmod(c,p,i):
    return (fmod(float(c.real),p)+i*fmod(float(c.imag),p))%p


def slots(arr,frame,sv,vv,p,i):
    return [(q,gmod(v,p,i)) for q,v in rational_slots(arr,frame,sv,vv)]


def rational_slots(arr,frame,sv,vv,grade=19,original=ENDPOINT_WT,highest=WT):
    sw,vw,hw,*_=frame
    ans=[]
    for m,h,s in arr:
        m,h=int(m),int(h)
        assert s==0 and m.bit_count()==grade
        J=[j for j in range(32) if m>>j&1]
        assert tuple(hw[h][k]+sum(sw[j][k] for j in J) for k in range(R))==original
        dest=[sv[j][0] for j in J]
        c=permutation_sign(dest)
        for j in J:
            c=c*sv[j][1]
        v,j=divmod(h,32)
        w,c1=vv[v+1]; k,c2=sv[j]
        c=c*c1*c2
        assert w!=0 and c
        dst=32*(w-1)+k
        assert tuple(hw[dst][k]+sum(sw[j][k] for j in dest) for k in range(R))==highest
        ans.append(((sum(1<<j for j in dest),dst),c))
    assert len({j for j,c in ans})==len(arr)
    return ans


def solve(A,b,p):
    Z=[[int(x)%p for x in row]+[int(y)%p] for row,y in zip(A,b,strict=True)]
    n=len(b)
    for j in range(n):
        k=next(k for k in range(j,n) if Z[k][j])
        Z[k],Z[j]=Z[j],Z[k]
        t=pow(Z[j][j],-1,p)
        Z[j]=[x*t%p for x in Z[j]]
        for k in range(n):
            if k!=j:
                x=Z[k][j]
                Z[k]=[(v-x*w)%p for v,w in zip(Z[k],Z[j],strict=True)]
    return [a[-1] for a in Z]


def adjoint_seed(ell,frame,p):
    sw,vw,hw,S,V,H,E,C=frame
    G=S.conj().T@S
    assert np.array_equal(G,diag(S))
    Hg=H.reshape(352,320)
    Hgram=Hg.conj().T@Hg
    assert not Hgram.imag.any() and np.array_equal(Hgram.real,Hgram.real.round())
    by_weight=defaultdict(list)
    for i,w in enumerate(hw):
        by_weight[w].append(i)
    by_mask=defaultdict(dict)
    for (mask,h),x in ell.items():
        by_mask[mask][h]=x
    out={}
    for m,y in by_mask.items():
        hs=by_weight[hw[next(iter(y))]]
        assert all(j in hs for j in y)
        scale=1
        for j in range(32):
            if m>>j&1:
                scale=scale*int(G[j,j].real)%p
        b=[y.get(j,0)*pow(scale,-1,p)%p for j in hs]
        ans=solve(Hgram[np.ix_(hs,hs)].real,b,p)
        out.update({(m,h):((a+p//2)%p)-p//2 for h,a in zip(hs,ans,strict=True) if a})
    return out


def write_rational_plan(path,grade,highest,mats,seed,probes):
    with path.open('w') as f:
        def put(*v):
            print(*v,file=f)
        if grade==19:
            put('FK_AST_B5_Q1',len(POS))
        else:
            put('FK_AST_B5_Q2',len(POS),grade)
        for a,((e,_,h),(g,_,j)) in reversed(list(zip(POS,mats,strict=True))):
            E,F=tuple(lcm(*(c.denominator for A in u for col in A for c in col.values()))
                      for u in ((e,h),(g,j)))
            cap=max_power(highest,a,min(grade,32-grade)+3)
            shift=coroot(highest,a)+coroot(RHO,a)
            put(cap,shift,int(a in SIM),E,F)
            for M,d in ((e,E),(h,E),(g,F),(j,F)):
                values=[(u,v,int(c*d)) for u,w in enumerate(M) for v,c in w.items()]
                put(len(values))
                for v in values:put(*v)
        put(len(seed))
        for (m,h),v in sorted(seed.items()):put(m,h,v)
        put(len(probes))
        for (m,h),_ in probes:put(m,h)


def run(fixture,endpoint,coeff,out):
    assert sh(fixture)==FICK
    out.mkdir(parents=True,exist_ok=True)
    frame,mats=root_matrices(json.loads(fixture.read_bytes()))
    sv,vv=rotor(frame)
    D=donor_test(mats,vv)
    print('donor exact',D['support'],D['initial_slot_after_projection'],flush=True)
    a=np.fromfile(endpoint/'source-keys.u32',dtype='<u4').reshape(-1,3)
    meta=json.loads((endpoint/'endpoint.json').read_text())
    r=meta['cases'][0]
    assert r['range']==[0,56] and r['momentum_polynomial_degree']==6
    a=a[:56]
    data=json.loads(coeff.read_text())
    assert data['input_sha256']['endpoint']==sh(endpoint/'endpoint.json')
    assert data['input_sha256']['routes']==sh(endpoint/'A3-routes.bin')
    ell={}
    for c in data['cases']:
        p,i=c['prime'],c['i_residue']
        assert i*i%p==p-1
        ell[p,i]={q:x*pow(v,-1,p)%p for (q,v),x in zip(
             slots(a,frame,sv,vv,p,i),c['H19_literal_endpoint_coefficients'],strict=True) if x}
        assert ell[p,i]
    seed=adjoint_seed(ell[257,241],frame,257)
    assert len(seed)>0
    probes=rational_slots(a,frame,sv,vv)
    exact_name='B5-rational.plan'
    write_rational_plan(out/exact_name,19,WT,mats,seed,probes)
    (out/'rotated-slots.json').write_text(json.dumps(
        [[m,h,str(Fraction(v.real)),str(Fraction(v.imag))] for (m,h),v in probes],indent=2)+'\n')
    B=[]
    for (p,i),l in ell.items():
        name=f'B5-{p}-{i}.plan'
        with (out/name).open('w') as f:
            def put(*v):
                print(*v,file=f)
            put('FK_AST_B5_1',p,len(POS))
            for a,((e,_,h),(g,_,j)) in reversed(list(zip(POS,mats,strict=True))):
                cap,shift=max_power(WT,a,16),coroot(WT,a)+coroot(RHO,a)
                assert 0<shift and shift+cap<p
                put(cap,shift,int(a in SIM))
                for M in (e,h,g,j):
                    values=[(u,v,fmod(c,p)) for u,w in enumerate(M) for v,c in w.items()]
                    assert all(z for _,_,z in values)
                    put(len(values))
                    for u,v,z in values:
                        put(u,v,z)
            def write(x):
                put(len(x))
                for (m,h),v in sorted(x.items()):
                    put(m,h,v%p)
            write(seed);write(l)
        B.append(dict(prime=p,i=i,plan=name,plan_sha256=sh(out/name),functional_terms=len(l)))
    (out/'stage.json').write_text(json.dumps(dict(schema='11d-frozen-covariant-Maxwell-B5-endpoint-v1',
        donor=D,witness_seed_integer_coefficients=[(m,h,v) for (m,h),v in sorted(seed.items())],
        doubled_dominant_weight=WT,normal_order=POS,source_exterior_degree=19,
        momentum_degree=6,rational_plan_sha256=sh(out/exact_name),
        rotated_slots_sha256=sh(out/'rotated-slots.json'),
        operands=dict(fixture=sh(fixture),endpoint=sh(endpoint/'endpoint.json'),
            source_keys=sh(endpoint/'source-keys.u32'),gpu_endpoint_coefficients=sh(coeff)),cases=B),
        indent=2,sort_keys=True)+'\n')
    print('staged',len(seed),'seed terms; endpoints',[(q['prime'],q['i'],q['functional_terms']) for q in B],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','endpoint','coefficients','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fixture,a.endpoint,a.coefficients,a.out)
