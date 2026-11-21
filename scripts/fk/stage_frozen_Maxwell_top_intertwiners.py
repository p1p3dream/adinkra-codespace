#!/usr/bin/env python3
"""Literal B5 highest-weight matrices for the 18 Maxwell top-band inputs."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import WEYL_GENERATOR, plus
from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import add

S=32
FULL=(1<<S)-1


def columns(m):
    return tuple({int(i): int(m[i,j]) for i in np.flatnonzero(m[:,j])}
                 for j in range(m.shape[1]))


def gamma_matrices(raw):
    G=np.zeros((11,S,S),dtype=np.complex128)
    for a,cols in enumerate(raw['gamma_columns']):
        for j,(i,c) in enumerate(cols):
            G[a,i,j]=c
    return G


def action_basis(raw, lowering=False):
    G=gamma_matrices(raw)
    C=np.zeros((S,S),dtype=np.complex128)
    for j,(i,c) in enumerate(raw['C_inverse_columns']):
        C[i,j]=-c
    eta=np.array([-1]+[1]*10)
    E=G*eta[:,None,None]
    V=np.zeros((11,11),dtype=np.complex128)
    V[0,0]=1j
    brackets=[]
    for j in range(5):
        a,b=2*j+1,2*j+2
        V[a,a]=V[a,b]=1
        V[b,a],V[b,b]=-1j,1j
        brackets.append(1j*G[a]@G[b])
    sw=tuple(product((-1,1),repeat=5))
    vw=((0,)*5,)+tuple(tuple(d if c==j else 0 for c in range(5))
                    for j in range(5) for d in (2,-2))
    isotropic=np.einsum('ab,aij->bij',V,E)
    vac=np.eye(S,dtype=np.complex128)
    for t in brackets:
        vac=(np.eye(S)-t)@vac
    v=vac[:,np.flatnonzero(vac.any(axis=0))[0]]
    spin=np.zeros((S,S),dtype=np.complex128)
    for j,w in enumerate(sw):
        u=v.copy()
        for a,k in enumerate(w):
            if k==1:
                u=isotropic[2*a+1]@u
        assert u.any()
        for a,t in enumerate(brackets):
            assert np.array_equal(t@u,w[a]*u)
        spin[:,j]=u
    Vd=V.conj().T / np.sum(np.abs(V)**2,axis=0).round()[:,None]
    sd=spin.conj().T / np.sum(np.abs(spin)**2,axis=0).round()[:,None]
    assert np.array_equal(Vd@V,np.eye(11)) and np.array_equal(sd@spin,np.eye(S))

    H=np.empty((11,S,10,S),dtype=np.complex128)
    H[1:]=np.einsum('ab,ij->aibj',V[1:,1:],spin)
    H[0]=np.einsum('ij,bjk,kn->ibn',-G[0],isotropic[1:],spin)
    # Exact gamma trace and spatial reconstruction.
    assert not np.einsum('aij,ajbn->ibn',E,H).any()
    def h_back(u):
        return np.einsum('ba,ij,ajcn->bicn',Vd[1:,1:],sd,u[1:]).reshape(320,320)
    assert np.array_equal(h_back(H),np.eye(320))
    hw=tuple(plus(a,b) for a in vw[1:] for b in sw)
    roots=[]
    for j in range(5):
        if lowering:
            M=(isotropic[2*j+3]@isotropic[2*j+2] if j<4
               else isotropic[2*j+2]@isotropic[0])
        else:
            M=isotropic[2*j+1]@(isotropic[2*j+4] if j<4 else isotropic[0])
        delta=tuple(2 if a==j else -2 if a==j+1 else 0 for a in range(5))
        if lowering:
            delta=tuple(-a for a in delta)
        comm=np.einsum('ij,ajk->aik',M,E)-np.einsum('aij,jk->aik',E,M)
        L=np.einsum('aij,bji->ab',E,comm)*eta[:,None]/S
        assert np.array_equal(np.einsum('ab,aij->bij',L,E),comm)
        B=C@G
        # Actual translation bracket, with lower momentum-coordinate action.
        assert np.array_equal(np.einsum('ab,bij->aij',L,B),
                              M.T@B+B@M)
        rS,rV=sd@M@spin,Vd@L@V
        rH=h_back(np.einsum('ab,bjcn->ajcn',L,H)+np.einsum('ij,ajcn->aicn',M,H))
        row=[]
        for A,w in ((rS,sw),(rV,vw),(rH,hw)):
            zz=2*A
            assert not zz.imag.any() and np.array_equal(zz.real,zz.real.round())
            z=columns(zz.real.astype(np.int64))
            assert any(z)
            assert all(w[i]==plus(w[k],delta) for k,col in enumerate(z) for i in col)
            row.append(z)
        roots.append((delta,*row))
    return sw,vw,hw,roots,spin,V,H


def weight_slots(sw,vw,hw,k,degree,h,target):
    slots=defaultdict(list)
    for i,h_w in enumerate(hw if h else [(0,)*5]):
        for j,p_w in enumerate(vw if degree else [(0,)*5]):
            slots[plus(h_w,p_w)].append((i,j))
    for missing in combinations(range(S),S-k):
        w=tuple(target[a]+sum(sw[z][a] for z in missing) for a in range(5))
        m=FULL ^ sum(1<<a for a in missing)
        for i,j in slots.get(w,()):
            yield m,i,j


def root_action(m,i,j,rs,rv,rh,k_h,k_p):
    z=m
    while z:
        b=z&-z
        q=b.bit_length()-1
        for r,c in rs[q].items():
            bit=1<<r
            if not m & bit:
                swaps=(m & (max(bit,b)-min(bit,b)) & ~min(bit,b)).bit_count()
                yield (m^b^bit,i,j),c*(-1)**swaps
        z^=b
    if k_h:
        for v,c in rh[i].items():
            yield (m,v,j),c
    if k_p:
        for v,c in rv[j].items():
            yield (m,i,v),c


def stage(fixture,out):
    out.mkdir(parents=True,exist_ok=True)
    wire=fixture.read_bytes()
    assert sha256(wire).hexdigest()=='869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'
    sw,vw,hw,roots,*_=action_basis(json.loads(wire))
    labels={}
    for name,h,p,k,expected in (('H31',1,0,31,1),('H29p',1,1,29,16),
                                 ('scale32',0,0,32,0),('scale30p',0,1,30,1)):
        dom=list(weight_slots(sw,vw,hw,k,p,h,WEYL_GENERATOR))
        ranges=[list(weight_slots(sw,vw,hw,k,p,h,plus(WEYL_GENERATOR,d)))
                for d,*_ in roots]
        offsets=np.cumsum([0]+[len(v) for v in ranges]).tolist()
        ix=[{key:offsets[a]+i for i,key in enumerate(v)} for a,v in enumerate(ranges)]
        sparse=[]
        for m,i,j in dom:
            col={}
            for (_,rs,rv,rh),find in zip(roots,ix,strict=True):
                for key,c in root_action(m,i,j,rs,rv,rh,h,p):
                    add(col,find[key],c)
            sparse.append(col)
        row=dict(expected_nullity=expected,coordinate_basis=dom,
                 root_target_counts=[len(r) for r in ranges],columns=sparse)
        if dom:
            row['coo']=coo(out/(name+'.coo'),sparse,offsets[-1])
        labels[name]=row
        print(name,len(dom),[len(r) for r in ranges],sum(map(len,sparse)),flush=True)
    (out/'highest-weight-stage.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-literal-B5-highest-weight-v1',
        fixture_sha256=sha256(wire).hexdigest(),cases=labels),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    stage(args.fixture,args.out)
