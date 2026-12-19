#!/usr/bin/env python3
"""A literal top Maxwell readout on the exact zero-cross-metric kernel."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from evaluate_frozen_Maxwell_top_metric import (
    I, P, P2_INV, FULL, MASK_INDEX, bit_labels, coefficients, init, metric_at,
    residue, seal_inputs, wedge_sign,
)
from count_frozen_Maxwell_top_packet import (
    VECTOR, WEYL_GENERATOR, exterior, multiplicity, tensor,
)
from seal_frozen_null_maxwell_top_seed import PLAN_SHA
from solve_frozen_Maxwell_global_metric_bands import check_integer, matmul
from stage_frozen_Maxwell_top_intertwiners import action_basis

TRI=tuple(combinations(range(32),3))
IDX={t:i for i,t in enumerate(TRI)}
ODD=tuple((-1)**j for j in range(32))
TRI_SIGN=np.array([(-1)**(sum(t)-3) for t in TRI],dtype=np.int64)


def make_bank(cl,plan,form,B,p,exact_cube=False):
    raw=plan.read_bytes()
    assert sha256(raw).hexdigest()==PLAN_SHA and raw[:8]==b'FKSTRA31'
    G=cl['gamma_columns']
    charge=[(j,-c) for j,c in cl['C_inverse_columns']]
    def act(m,s):
        j,c=charge[s]
        for a in range(10,-1,-1):
            if m>>a&1:
                j,k=G[a][j]
                c*=k*(-1 if a==0 else 1)
        return j,c
    sel=[a for a in struct.iter_unpack('<7i',raw[12:]) if a[0]==form]
    gs={x:[act(x,j) for j in range(32)] for a in sel for x in a[2:4]}
    cube=np.zeros((11,32,len(TRI)),dtype=np.int64)
    linear=np.zeros((11,32,32),dtype=np.int64)
    scalar=np.zeros((32,32),dtype=np.int64)
    for _,kind,k,l,v,axis,mul in sel:
        if kind==2:
            for s,(d,c) in enumerate(gs[k]):
                scalar[d,s]+=11*I*P2_INV*mul*c
            continue
        for s,(f,cf) in enumerate(gs[l]):
            if kind==1:
                linear[v,s,f]+=I*P2_INV*mul*cf*int(p[axis])
            else:
                for e,(d,cd) in enumerate(gs[k]):
                    c=mul*cf*cd
                    if d!=e and d!=f and e!=f:
                        inv=int(d>e)+int(d>f)+int(e>f)
                        cube[v,s,IDX[tuple(sorted((d,e,f)))]]+=(-1)**inv*c
                    linear[v,s,f]+=int(B[d,e])*c
                    linear[v,s,e]-=int(B[d,f])*c
                    linear[v,s,d]+=int(B[e,f])*c
    def typed(inb):
        res=[]
        for v in range(1,11):
            for s in range(32):
                j,e=G[v][s]
                k,g=G[0][j]
                a,x=charge[s]
                b,y=charge[k]
                res.append(x*inb[v,a]-e*g*y*inb[0,b])
        return np.stack(res)
    rawcube=typed(cube)
    if exact_cube:
        return rawcube
    return rawcube%P,typed(linear)%P,scalar%P


def action31(C,B):
    # A Weyl cubic has part of degree +1 given by the three ways to
    # contract one of its left generators with the right exterior word.
    out=np.zeros((len(TRI),32),dtype=np.int64)
    for j,(a,b,c) in enumerate(TRI):
        for u,v,w,sign in ((c,a,b,1),(b,a,c,-1),(a,b,c,1)):
            for missing,killed in ((v,w),(w,v)):
                i=missing
                m=FULL^(1<<i)
                k=m^(1<<killed)
                out[j,i]+=sign*int(B[u,killed])*wedge_sign(killed,m)*(
                    wedge_sign(w,k)*wedge_sign(v,k|(1<<w)))
    return (C@out)%P


def exact_float_product(a,b):
    assert int(np.max(np.abs(a)))*int(np.max(np.abs(b)))*a.shape[-1]<2**53
    t=a.astype(np.float64)@b.astype(np.float64)
    assert np.array_equal(t,t.round())
    return t.astype(np.int64)%P


def exterior3_transform(d,select,exact=False):
    i,j,k=np.array(TRI).T
    ans=[]
    for row in range(0,len(select),256):
        a,b,c=np.array([TRI[s] for s in select[row:row+256]]).T
        x=lambda v,w:d[v[None,:],w[:,None]]
        a0,a1,a2=x(a,i),x(a,j),x(a,k)
        b0,b1,b2=x(b,i),x(b,j),x(b,k)
        c0,c1,c2=x(c,i),x(c,j),x(c,k)
        t=a0*(b1*c2-b2*c1)-a1*(b0*c2-b2*c0)+a2*(b0*c1-b1*c0)
        if exact:
            assert 24*int(np.max(np.abs(d.real)+np.abs(d.imag)))**3<2**53
            ans.append(check_integer(t))
        else:
            ans.append(t%P)
    return ans


def evaluate(data,ops,plan):
    v,s,sd,h,_,brackets=ops
    p=np.array((1,1)+(0,)*9,dtype=np.int64)
    B=(I*P2_INV*np.einsum('a,aij->ij',p,brackets))%P
    # Highest generator C=(e1-i e2)^(e3-i e4)^(e5-i e6)^(e7-i e8).
    # At this p the top G_0357 is precisely A_357 and (p^I_p C)_0357 = 1.
    C,L,Z=make_bank(data['Clifford'],plan,(1<<3)|(1<<5)|(1<<7),B,p)
    M31=((L*np.array(ODD))+action31(C,B))%P
    M31=((h.T@M31)@(sd.T*np.array(ODD)[:,None]))%P*np.array(ODD)
    M30=(sd@Z@sd.T)%P
    CC=coefficients(data,p@v)
    selected=sorted({IDX[tuple(bit_labels(FULL^m))]
                     for label,_,x in CC if label=='H29p' for m,_,_ in x})
    rev={j:k for k,j in enumerate(selected)}
    Q=(h.T@C)%P
    A=np.concatenate([exact_float_product(Q,T) for T in exterior3_transform(sd,selected)],axis=1)
    score=[]
    for lab,_,coords in CC:
        y=0
        for m,j,x in coords:
            q=tuple(bit_labels(FULL^m))
            if lab=='H31':
                val=M31[j,q[0]]
            elif lab=='H29p':
                k=IDX[q]
                val=A[j,rev[k]]*TRI_SIGN[k]
            else:
                a,b=q
                val=(M30[a,b]-M30[b,a])*(-1)**(a+b-1)
            y+=int(val)*int(x)
        score.append(y%P)
    return score


def qires(a,b):
    a,b=Fraction(a),Fraction(b)
    return (residue(a.numerator,a.denominator)+I*residue(b.numerator,b.denominator))%P


def exact_witness(data,plan,metric,witness,anchor,form):
    # The archived first witness uses only the uncontracted H29 block.
    # Recompute that witness's actual rational coefficient, not just a residue.
    _,_,_,_,spin,V,H=action_basis(data['Clifford'])
    sd=spin.conj().T/np.sum(np.abs(spin)**2,axis=0).round()[:,None]
    den=lcm(*(getattr(z,c).as_integer_ratio()[1] for z in sd.flat for c in ('real','imag')))
    sd=check_integer(sd*den)
    p=np.array(anchor,dtype=np.int64)
    C=make_bank(data['Clifford'],plan,sum(1<<a for a in form),
                np.zeros((32,32),dtype=np.int64),p,exact_cube=True)
    Q=matmul(H[1:].reshape(320,320).T,C)
    coord=data['stage']['cases']['H29p']['coordinate_basis']
    frame=data['exact_kernel']['cases']['H29p']['kernel_basis']
    x={}
    vals=p@V
    for j,a,b in witness:
        assert Fraction(b)==0 and 1<=j<=16
        sc=Fraction(a)*metric['column_multipliers_to_make_Gaussian_integer'][j]
        for u,n,d in frame[j-1]:
            m,h,k=coord[u]
            c=sc*Fraction(n,d)
            assert c.denominator==1
            coeff=complex(vals[k])*c.numerator
            if coeff:
                t=(h,IDX[tuple(bit_labels(FULL^m))])
                x[t]=x.get(t,0)+coeff
    assert all(z.real==int(z.real) and z.imag==int(z.imag) and abs(z)<2**53 for z in x.values())
    selected=sorted({t for _,t in x})
    rev={j:k for k,j in enumerate(selected)}
    out=[]
    for W in exterior3_transform(sd,selected,True):
        # Partition dot products so the exactness bound applies to each even
        # if a later candidate has larger coefficients. Sample uses one tile.
        out.append(matmul(Q,W))
    tab=np.concatenate(out,axis=1)
    real=imag=0
    for (h,t),z in x.items():
        a=tab[h,rev[t]]
        r,s=int(a.real),int(a.imag)
        b,c=int(z.real),int(z.imag)
        sg=int(TRI_SIGN[t])
        real+=sg*(r*b-s*c)
        imag+=sg*(r*c+s*b)
    return Fraction(real,den**3),Fraction(imag,den**3)


def independent_metric_comparison(metric,data,ops):
    # Dense null point distinct from all five first GPU canaries.
    a=(1,0,-1,1,0,1,0,-1,0)
    d=sum(x*x for x in a)
    p=np.array((1+d,1-d,*(2*x for x in a)),dtype=np.int64)
    assert -p[0]**2 + p[1:]@p[1:] == 0
    target=metric_at(data,ops,p)
    scale=np.array(metric['column_multipliers_to_make_Gaussian_integer'])%P
    test=np.zeros(target.shape,dtype=np.int64)
    for (mask,k,*monomial),row in metric['exact_nonzero_rows']:
        q=int(np.prod(p[list(monomial)]))
        for j,(r,i) in row.items():
            test[55*MASK_INDEX[mask]+k,int(j)]+=((r+I*i)%P)*q
    assert np.array_equal(test%P,target*scale%P)
    return dict(anchor=p.tolist(),coefficient_cells=int(test.size))


def run(root,stage,kernel,metric,out):
    hashes,data=seal_inputs(root,stage,kernel)
    m=json.loads(metric.read_text())
    assert m['input_sha256']==hashes
    p=root/'physical-fk-pure-primitive-source-20261119'
    plan=p/'strict-A3-formal-plan.bin'
    ops=init(data)
    scores=evaluate(data,ops,plan)
    g=[x*(s%P)%P for x,s in zip(scores,m['column_multipliers_to_make_Gaussian_integer'],strict=True)]
    cuts=[sum(g[j]*qires(a,b) for j,a,b in v)%P for v in m['kernel_in_scaled_B5_basis']]
    assert any(cuts), 'No nonzero witness at this prime; not an obstruction without an exact upper bound.'
    idx=next(i for i,x in enumerate(cuts) if x)
    witness=m['kernel_in_scaled_B5_basis'][idx]
    anchor=(1,1)+(0,)*9
    real,imag=exact_witness(data,plan,m,witness,anchor,(3,5,7))
    assert (real or imag) and qires(real,imag)==cuts[idx]
    from collections import Counter
    assert multiplicity(tensor(Counter(VECTOR),exterior(VECTOR,3)),WEYL_GENERATOR)==1
    extra=[]
    for axis,form,ref in ((2,(3,5,7),(imag,-real)),(3,(1,5,7),(-real,-imag))):
        p2=tuple(int(a in (0,axis)) for a in range(11))
        z=exact_witness(data,plan,m,witness,p2,form)
        assert z==ref
        extra.append(dict(anchor=p2,top_A3_component=form,value=list(map(str,z))))
    pol=independent_metric_comparison(m,data,ops)
    obj=dict(schema='11d-frozen-Maxwell-leading-metric-cleared-top-v1',
             input_sha256=dict(hashes,global_metric=sha256(metric.read_bytes()).hexdigest(),
                               strict_A3_plan=PLAN_SHA),
             prime=P,residue_i=I,anchor=anchor,top_G_component=(0,3,5,7),
             raw_frame_scores=scores,scaled_frame_scores=g,metric_kernel_scores=cuts,
             nonzero_witness_index=idx,nonzero_witness_residue=cuts[idx],
             exact_top_readout=[str(real),str(imag)],
             extra_exact_top_polarizations=extra,
             equivariant_top_A3_linear_momentum_multiplicity=1,
             symbolic_vs_direct_metric=pol,
             exact_metric_zero_witness_in_scaled_B5_basis=witness,
             scope='Nonzero top Maxwell readout with global metric PBW 32 and 30 zero. Lower bands and selected equations not tested.')
    out.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
    print('nonzero top readout',idx,cuts[idx],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','kernel','metric','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.results,a.stage,a.kernel,a.metric,a.out)
