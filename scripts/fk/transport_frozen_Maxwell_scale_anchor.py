#!/usr/bin/env python3
"""Carry exact scalar frames from the first-plane chart to the literal fourth-plane chart."""
import argparse
from fractions import Fraction
import json
from math import gcd,lcm
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_B5_endpoint import POS,root_matrices,mono_columns
from stage_frozen_Maxwell_B5_frame import sha
from stage_frozen_Maxwell_anchor_relations import exact_actions,step


def J(path):
    return json.loads(path.read_text())


def sparse_to_dense(X):
    a=np.zeros((len(X),len(X)),dtype=np.complex128)
    for j,col in enumerate(X):
        for k,c in col.items():
            a[k,j]=float(c)
    return a


def rotation(frame,roots):
    root=(2,0,0,-2,0)
    E,F=roots[POS.index(root)]
    tables=[]
    for X,Y in zip(E[:2],F[:2],strict=True):
        e=sparse_to_dense(X);f=sparse_to_dense(Y);I=np.eye(len(e))
        assert not (e@e).any() and not (f@f).any()
        W=(I+e)@(I-f)@(I+e)
        A=mono_columns(W)
        Q=[]
        for j,c in A:
            assert not c.imag
            x=Fraction(float(c.real))
            assert x and (abs(x.numerator)&(abs(x.numerator)-1))==0 and (x.denominator&(x.denominator-1))==0
            Q.append((j,x))
        tables.append(Q)
    sd,vd=tables
    V=frame[1]
    for j,c in enumerate(V):
        w=list(c); w[0],w[3]=w[3],w[0]
        assert V[vd[j][0]]==tuple(w)
    assert vd[2][0]==8
    # determinant on the four plus vectors is one.
    idx=[vd[j][0] for j in (1,3,5,7)]
    inv=sum(x>y for j,x in enumerate(idx) for y in idx[j+1:])
    assert sorted(idx)==[1,3,5,7]
    v=Fraction((-1)**inv)
    for j in (1,3,5,7):v*=vd[j][1]
    assert v==1
    return sd,vd[2][1]


def wt(mask,sw):
    return tuple(sum(sw[j][k] for j in range(32) if mask>>j&1) for k in range(5))


def transport(fixture,scales,out,packet='matter',sector='Maxwell'):
    out.mkdir(parents=True,exist_ok=True)
    raw=J(fixture)
    card=J(scales/'exact-scale-seal.json')
    assert card['fixture_sha256']==sha(fixture)
    frame,roots=root_matrices(raw)
    S,momentum=rotation(frame,roots)
    sw=frame[0]
    _,exact=exact_actions(raw)
    entries=[]
    high={'Maxwell':(2,2,2,2,0),'Rarita':(3,3,1,1,1),'Einstein':(4,4,0,0,0)}[sector]
    weight={'Maxwell':32,'Rarita':33,'Einstein':34}[sector]+(2 if packet=='metric' else 0)
    for s in next(x for x in card['cases'] if (x['sector'],x['packet'])==(sector,packet))['blocks']:
        f=scales/s['operands']
        assert sha(f)==s['operands_sha256']
        A=np.load(f)
        p=int(s['slot'].split('-p')[1]);r=weight-2*p
        v=A['values']
        assert v.shape==(s['columns'],s['highest_kernel_dimension'])
        if not s['highest_kernel_dimension']:
            continue
        original=(high[0]-2*p,*high[1:])
        target=tuple(original[j] for j in (3,1,2,0,4))
        masks=[]
        den=[]
        for m in map(int,A['masks']):
            assert m.bit_count()==r and wt(m,sw)==original
            z=[S[j] for j in range(32) if m>>j&1]
            destinations=[j for j,c in z]
            inv=sum(a>b for u,a in enumerate(destinations) for b in destinations[u+1:])
            c=Fraction((-1)**inv)*momentum**(-p)
            for _,x in z:c*=x
            new=sum(1<<j for j in destinations)
            assert wt(new,sw)==target
            masks.append(new);den.append(c)
        d=lcm(*(x.denominator for x in den))
        c=np.asarray([int(x*d) for x in den],dtype=np.int64)
        cap=max(map(abs,map(int,c)))*max(map(abs,map(int,v.ravel())))
        assert cap<2**62
        X=v.astype(np.int64)*c[:,None]
        content=[gcd(*map(int,x)) for x in X.T]
        assert all(k>0 for k in content)
        X//=np.asarray(content)
        sort=np.argsort(masks)
        w=np.asarray(masks,dtype=np.uint32)[sort]; X=X[sort]
        assert len(set(w.tolist()))==len(w)
        # Verify the null-pair relations directly in the rotated literal chart.
        for j,(_,e,f0) in enumerate(exact):
            op=f0 if j==0 else e
            for c in X.T:
                assert not step({(int(m),0):int(a) for m,a in zip(w,c,strict=True) if a},op,True)
        g=out/(s['slot']+'.npz')
        np.savez_compressed(g,masks=w,values=X)
        entries.append(dict(slot=s['slot'],exterior_degree=r,momentum_degree=p,
                            literal_weight=target,columns=X.shape[1],coordinates=X.shape[0],
                            original_sha256=sha(f),operand=g.name,sha256=sha(g),
                            exact_five_anchor_checks=5*X.shape[1],
                            common_dyadic_denominator=d,primitive_divisors=content))
        print(s['slot'],X.shape,flush=True)
    (out/'literal-scale.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-scalar-fourth-plane-transport-v1',
        fixture_sha256=sha(fixture),first_plane_scale_sha256=sha(scales/'exact-scale-seal.json'),
        momentum_rotor_phase=str(momentum),packet=packet,sector=sector,cases=entries),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('fixture','scales','out'):p.add_argument(n,type=Path)
    p.add_argument('--packet',choices=('matter','metric'),default='matter')
    p.add_argument('--sector',choices=('Maxwell','Rarita','Einstein'),default='Maxwell')
    a=p.parse_args()
    transport(a.fixture,a.scales,a.out,a.packet,a.sector)
