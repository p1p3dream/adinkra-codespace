#!/usr/bin/env python3
"""Exact source records and Weyl routes for the complete degree-31 replay."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_recoupled_metric import ANCHOR
from evaluate_frozen_Maxwell_top_metric import FULL, MASK_INDEX, bit_labels, seal_inputs
from check_frozen_Maxwell_metric_cleared_top import TRI,IDX
from solve_frozen_Maxwell_global_metric_bands import exact_metric_setup
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices
from transport_frozen_Maxwell_receivers import digest

PAIR=tuple(combinations(range(32),2))
PAIR_INDEX={v:i for i,v in enumerate(PAIR)}
CUBE=320*len(TRI)
LINE=320*32
NFORMS=165


def source_inputs(data,received,V):
    out={}
    def put(k,j,z):
        if z:
            cs=out.setdefault(k,{})
            cs[j]=cs.get(j,0)+int(z)
    scales=[]
    j=0
    p=ANCHOR@V
    assert all(y== (2 if i==7 else 0) for i,y in enumerate(p))
    for name in ('H31','H29p','scale30p'):
        keys=data['stage']['cases'][name]['coordinate_basis']
        for c in data['exact_kernel']['cases'][name]['kernel_basis']:
            l=lcm(*(s for _,_,s in c))
            for a,r,s in c:
                m,h,v=keys[a]
                q=int(p[v].real) if name.endswith('p') else 1
                put((m,h,name.startswith('scale')),j,r*(l//s)*q)
            scales.append(str(l))
            j+=1
    lower=json.loads((received/'received.json').read_text())
    for k in lower['cases']:
        f=received/(k['slot']+'.npz')
        assert digest(f)==k['received_sha256']
        z=np.load(f)
        a=z['values']
        for i,(m,h,_) in enumerate(z['coordinates']):
            m,h=int(m),int(h)
            for c in np.flatnonzero(a[i]):
                put((m,h,k['slot'].startswith('scale')),j+int(c),a[i,c])
        scales.extend(k['input_divisors'])
        j+=a.shape[1]
    assert j==71
    keys=sorted(out)
    X=np.zeros((len(keys),j),dtype=np.int64)
    for i,k in enumerate(keys):
        for c,z in out[k].items():
            X[i,c]=z
    assert np.all(np.any(X,axis=0))
    return keys,X,scales


def sign(k,m):
    return -1 if (m&((1<<k)-1)).bit_count()&1 else 1


def routes(keys,B):
    con=[]
    for i in range(32):
        hit=[(int(j),complex(B[i,j])) for j in np.flatnonzero(B[i])]
        assert len(hit)<=1
        con.append(hit[0] if hit else (-1,0j))
    terms=[[] for _ in MASK_INDEX]
    raw_counts=defaultdict(int)
    for src,(m,h,is_scalar) in enumerate(keys):
        r=m.bit_count()
        active=tuple((j,k,c) for j,(k,c) in enumerate(con) if c and (m>>k)&1)
        # Normal-order a Weyl product. Each contraction word acts right to
        # left before the wedge word. The shuffle moves contractions right.
        kinds=(0,2) if is_scalar else (1,3)
        for d in kinds:
            for target in (30,32):
                q=(r+d-target)
                if q<0 or q&1 or q//2>d:
                    continue
                q//=2
                for contracted in combinations(active,q):
                    kk=m
                    f=1+0j
                    for _,j,c in reversed(contracted):
                        if not kk>>j&1:
                            f=0
                            break
                        f*=c*sign(j,kk)
                        kk^=1<<j
                    if not f:
                        continue
                    Q=tuple(v[0] for v in contracted)
                    choices=tuple(j for j in bit_labels(FULL^kk) if j not in Q)
                    for W in combinations(choices,d-q):
                        dest=kk
                        s=(-1)**sum(a<b for a in Q for b in W)
                        for j in reversed(W):
                            s*=sign(j,dest)
                            dest^=1<<j
                        label=tuple(sorted(Q+W))
                        if d==3:
                            op=h*len(TRI)+IDX[label]
                        elif d==1:
                            op=CUBE+h*32+label[0]
                        elif d==2:
                            op=CUBE+LINE+PAIR_INDEX[label]
                        else:
                            assert d==0
                            op=CUBE+LINE+len(PAIR)
                        y=f*s
                        assert y.real==int(y.real) and y.imag==int(y.imag)
                        terms[MASK_INDEX[dest]].append((op,src,int(y.real),int(y.imag)))
                        raw_counts[f'{r}:{d}:{target}']+=1
    offsets=[0]
    for b in terms:
        offsets.append(offsets[-1]+len(b))
    return np.array([r for b in terms for r in b],dtype=np.int64),offsets,raw_counts


def run(results,replay,upper_stage,upper_kernel,out):
    hashes,data=seal_inputs(results,upper_stage,upper_kernel)
    cl=data['Clifford']
    _,_,_,_,S,V,H=action_basis(cl)
    _,_,_,B=exact_metric_setup(data)
    brackets=(B[7]+1j*B[8])/2
    assert all(np.array_equal(K,K.round()) for K in (brackets.real,brackets.imag))
    keys,X,scales=source_inputs(data,replay/'received',V)
    R,o,c=routes(keys,brackets)
    out.mkdir(parents=True,exist_ok=True)
    Sinv=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    div=lcm(*(getattr(z,k).as_integer_ratio()[1] for z in Sinv.flat for k in ('real','imag')))
    def number(v):
        a=np.stack((v.real,v.imag),axis=-1)
        assert np.array_equal(a,a.round())
        return a.astype(np.int32)
    gamma=cl['gamma_columns']
    charge=[(i,-c) for i,c in cl['C_inverse_columns']]
    Ch=np.zeros((32,32),dtype=np.int32)
    for j,(i,z) in enumerate(charge):
        Ch[i,j]=z
    raw_q=1j*(Ch@(gamma_matrices(cl)[7]+1j*gamma_matrices(cl)[8]))
    G=np.empty((2048,32),dtype=np.int16)
    for m in range(2048):
        for j,(i,c) in enumerate(charge):
            for a in reversed(tuple(bit_labels(m))):
                i,z=gamma[a][i]
                c*=z*(-1 if a==0 else 1)
            G[m,j]=c*(i+1)
    dt=np.zeros((320,4),dtype=np.int16)
    for v in range(1,11):
        for s in range(32):
            j,x=gamma[v][s]
            k,y=gamma[0][j]
            t,a=charge[s]
            u,b=charge[k]
            dt[(v-1)*32+s]=v,t,a,u+32*int(-x*y*b<0)
    np.savez_compressed(out/'stage.npz',X=X,routes=R,offsets=np.array(o),source_keys=np.array(keys),
        S_inv=number(Sinv*div),S=number(S),H=number(H[1:].reshape(320,320)),
        B=number(brackets),p=number(ANCHOR),div=div)
    G.astype('<i2').tofile(out/'gamma.i16')
    dt.astype('<i2').tofile(out/'h-dual.i16')
    number(raw_q).astype('<i2').tofile(out/'raw-twoB.i16')
    for f in ('raw-DA3-primitive-curl.npz','descendant-bank.json'):
        (out/f).write_bytes((replay/'descendant'/f).read_bytes())
    (out/'manifest.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-degree31-stage-v1',
        input_sha256=dict(hashes,received=digest(replay/'received/received.json')),
        shapes=dict(source=X.shape,A3_routes=R.shape),
        route_counts=c,cartan_derivative_inverse_denominator=div,source_scales=scales,
        data_sha256={f:digest(out/f) for f in ('stage.npz','gamma.i16','h-dual.i16','raw-twoB.i16',
            'raw-DA3-primitive-curl.npz','descendant-bank.json')},
        ),indent=2,sort_keys=True)+'\n')
    print(X.shape,R.shape,max(np.diff(o)),div,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','replay','upper_stage','upper_kernel','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.results,a.replay,a.upper_stage,a.upper_kernel,a.out)
