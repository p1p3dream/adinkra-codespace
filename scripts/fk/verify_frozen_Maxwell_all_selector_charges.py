#!/usr/bin/env python3
"""Verify the literal selector in all 32 charges from weighted A3 data."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump


def packed(out,prefix,rows):
    ptr=[0];ix=[];re=[];im=[];cap=0
    for items in rows:
        z=0
        for j,c in sorted(items.items()):
            r,i=int(c.real),int(c.imag)
            assert c==complex(r,i)
            if r or i:
                ix.append(j);re.append(r);im.append(i);z+=abs(r)+abs(i)
        cap=max(cap,z);ptr.append(len(ix))
    out[prefix+'_ptr']=np.array(ptr,dtype=np.int64)
    out[prefix+'_ix']=np.array(ix,dtype=np.int32)
    out[prefix+'_re']=np.array(re,dtype=np.int64)
    out[prefix+'_im']=np.array(im,dtype=np.int64)
    return cap


def accumulate(dst,k,v):
    c=dst.get(k,0)+v
    if c:dst[k]=c
    else:dst.pop(k,None)


def stage(fixture,weights,matter,selector,metric_layout,out):
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    from stage_frozen_Maxwell_weighted_rows import encode,halves,stage_coords
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets,buckets
    from evaluate_frozen_Maxwell_top_metric import wedge_sign

    W=np.load(weights);F=np.load(matter/'full-layout.npz')
    C=J(fixture); sw,vw,_,_,S,V,_=action_basis(C)
    B=F['bracket'];assert np.array_equal(B,B.T) and np.count_nonzero(B)==16
    spin=lambda v,s:tuple(a+b for a,b in zip(v,s,strict=True))
    counts=[spin(v,s) for v in vw for s in sw]
    T=halves(sw,16)
    Y=np.concatenate([stage_coords(T,counts,r,(35-r)//2) for r in range(31,14,-2)])
    Y=Y[Y[:,1]//32!=8]
    assert len(Y) and len({tuple(map(int,t)) for t in Y})==len(Y)
    Y1=buckets(Y)
    L=np.load(metric_layout/'target-selector-routes.npz')
    H=L['metric_coords']
    chart=[tuple(map(int,x)) for x in W['metric_chart_fields']]
    A=F['A3_rows']
    X=np.load(selector/'metric-selector-bank.npz')
    assert J(selector/'metric-selector-bank.json')['operand_sha256']==sha(selector/'metric-selector-bank.npz')
    q,q1=map(int,X['Q_indices'])
    Q=2*int(B[q,q1])*1j
    assert Q==-8192j

    def ci(tag):
        a=W[tag]
        return (a[...,0]+1j*a[...,1])/int(W[tag+'_div'])
    si,v3,vi=ci('SI'),ci('V3'),ci('VI')
    z=X['psi540'].reshape(11,32,165,32).astype(np.complex128)
    z=np.einsum('va,ub,abfc,fg,dc->vugd',vi,si,z,v3,si,optimize=True).reshape(352,5280)
    t,d=encode(z)
    dpsi=540*d
    Pbank=t[...,0].astype(np.complex128)+1j*t[...,1]
    Vrows=[{} for _ in Y]
    order=sorted(Y1)
    for mask,routes in zip(order,arrow_buckets(A,order,B),strict=True):
        for h,i in Y1[mask]:
            row=Vrows[i]
            for op,src,k in routes:
                phase=(1 if k>0 else -1)*(4096j)**(abs(k)-1)
                c=Pbank[h,op]*phase
                if c:accumulate(row,src,c)

    # Independently derive all 32 spinor couplings in the Cartan basis.
    g=C['gamma_columns']
    charge={a:(d,z) for d,(a,z) in enumerate(C['C_inverse_columns'])}
    gamma=np.zeros((11,32,32),dtype=np.int64)
    for a,m in enumerate(g):
        for s,(v,z) in enumerate(m):
            d,c=charge[v]
            gamma[a,d,s]=(-1 if a==0 else 1)*c*z
    gg=np.einsum('va,dj,ads,st->jvt',vi,S,gamma,S,optimize=True)/4
    gl,dl=encode(gg)
    gl=gl[...,0].astype(np.complex128)+1j*gl[...,1]
    gl_terms=[]
    for a in range(32):
        tmp=[]
        for j in range(352):
            v,s=divmod(j,32)
            col={}
            for k,(u,w) in enumerate(chart):
                x=0
                if v==u:x+=gl[a,w,s]
                if v==w:x+=gl[a,u,s]
                if x:col[k]=x
            if v==8:assert not col, 'the momentum spinor gauge must descend'
            tmp.append(col)
        gl_terms.append(tmp)
    # Every upper-triangle component is stored exactly once.
    def dact(m,a):
        b=1<<a
        if not m&b:yield m|b,wedge_sign(a,m)
        for k in np.flatnonzero(B[a]):
            k=int(k)
            if m>>k&1:
                v=m^(1<<k)
                yield v,wedge_sign(k,v)*int(B[a,k])*1j

    hf=[tuple(map(int,x)) for x in H]
    hidx={key:i for i,key in enumerate(hf)}
    hm={key:{} for key in hf}
    charges=(q,q1)
    for n,(mask,f) in enumerate(Y):
        m,u=int(mask),int(f)
        for a in charges:
            for k,c in gl_terms[a][u].items():
                for b in charges:
                    for v,z in dact(m,b):
                        accumulate(hm.setdefault((v,k),{}),n,c*z)

    mkeys=hf+sorted(set(hm)-set(hf))
    yoff=len(hf)
    rr={}
    for a in range(32):
        for n,(m,f) in enumerate(hf):
            for v,c in dact(m,a):
                accumulate(rr.setdefault((a,v,f),{}),n,c)
        for n,(mask,f) in enumerate(Y):
            for k,c in gl_terms[a][int(f)].items():
                accumulate(rr.setdefault((a,int(mask),k),{}),yoff+n,-Q*c)

    # Trace constraints on the ordinary metric quotient.
    G=V.T@(np.array([-1]+[1]*10)[:,None]*V)
    assert not G.imag.any()
    tr={}
    for n,(mask,f) in enumerate(hf):
        i,j=chart[f]
        c=int(G[i,j].real)*(1 if i==j else 2)
        if c:accumulate(tr.setdefault(mask,{}),n,c)

    out.mkdir(parents=True,exist_ok=True)
    ary=dict(matter_a3_coords=A,psi_quotient_coords=Y,metric_coords=H,
         all_double_charge_coords=np.array(mkeys,dtype=np.uint32),
         residue_coords=np.array(sorted(rr),dtype=np.uint64),
         trace_keys=np.array(sorted(tr),dtype=np.uint32),Q_square=np.array([int(Q.real),int(Q.imag)]),
         psi_denominator=dpsi,coupling_denominator=dl)
    capP=packed(ary,'psi',Vrows)
    capH=packed(ary,'metric',[hm[k] for k in mkeys])
    capR=packed(ary,'residual',[rr[k] for k in sorted(rr)])
    capT=packed(ary,'trace',[tr[k] for k in sorted(tr)])
    f=out/'full-selector.npz'
    np.savez_compressed(f,**ary)
    data=dict(schema='11d-frozen-Maxwell-direct-all-selector-charges-v1',
         A3_columns=len(A),psi_rows=len(Y),metric_quotient_rows=len(H),
         outside_metric_rows=len(mkeys)-len(H),selector_rows=len(rr),trace_rows=len(tr),
         all_32_charge_checked_geometry=True,coupling_scale=int(dl),psi_scale=int(dpsi),
         bound=int(capP*max(capH,capR*max(1,capH),capT*capH)),
         coefficient_caps=dict(psi=capP,metric=capH,residual=capR,trace=capT),
         operand_sha256=sha(f),inputs=dict(fixture=sha(fixture),selector=sha(selector/'metric-selector-bank.npz'),
                      weights=sha(weights),layout=sha(matter/'layout.json'),metric_layout=sha(metric_layout/'target-selector-routes.npz')))
    dump(out/'full-selector.json',data)
    print(data,flush=True)


def cpu_sparse_apply(A,tag,v,p,i):
    a=(A[tag+'_re']+i*A[tag+'_im'])%p
    ptr=A[tag+'_ptr']
    active=np.diff(ptr)>0
    assert int(np.diff(ptr).max(initial=0))*(p-1)**2<2**63
    vals=a*(v[A[tag+'_ix']]%p)
    out=np.zeros(len(active),dtype=np.int64)
    if active.any():
        out[active]=np.add.reduceat(vals,ptr[:-1][active])%p
    return out


def check(fixture,selector,field):
    P0=J(selector/'full-selector.json')
    f=selector/'full-selector.npz'
    assert P0['operand_sha256']==sha(f) and P0['inputs']['fixture']==sha(fixture)
    G=np.load(f);A=np.load(field/'metric-target.mod257.npz')
    assert J(field/'metric-target.mod257.json')['output_sha256']==sha(field/'metric-target.mod257.npz')
    p,i=257,16
    F=G['metric_coords'];assert np.array_equal(F,A['coordinates'])
    m=len(F)
    v=A['matter_A3'].astype(np.int64)
    assert len(v)==len(G['matter_a3_coords'])
    y=cpu_sparse_apply(G,'psi',v,p,i)
    h=cpu_sparse_apply(G,'metric',y,p,i)
    assert not h[m:].any(),('forbidden metric',int(np.count_nonzero(h[m:])))
    z=np.r_[h[:m],y]
    c=cpu_sparse_apply(G,'residual',z,p,i)
    if c.any():
        rows=[(G['residue_coords'][j].tolist(),int(c[j])) for j in np.flatnonzero(c)[:8]]
        raise AssertionError(('all-charge residual',int(np.count_nonzero(c)),rows))
    assert not cpu_sparse_apply(G,'trace',h,p,i).any()
    div=(int(G['psi_denominator'])*int(G['coupling_denominator'])*
         (int(G['Q_square'][0])+i*int(G['Q_square'][1])))%p
    hh=(-h[:m]*pow(div,-1,p))%p
    assert np.array_equal(hh,A['residues']%p),(int(np.count_nonzero(hh!=A['residues']%p)))
    dump(selector/'full-selector-mod257.json',dict(schema='11d-frozen-Maxwell-all-selector-charges-mod257-v1',
                 prime=p,imag=i,A3_source_sha256=sha(field/'metric-target.mod257.npz'),
                 selector_operand_sha256=sha(f),all_charges=32,selector_rows=len(c),
                 forbidden_metric_rows=len(h)-m,exact_trace_rows=len(G['trace_keys']),
                 metric_target_independent_parity=True,nonzero_selector_residual=0))
    print('checked all 32 charge residuals',len(c),'and metric chart parity',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for n,seq in (('stage',('fixture','weights','matter','selector','metric_layout','out')),
                  ('check',('fixture','selector','field'))):
        a=q.add_parser(n)
        for k in seq:a.add_argument(k,type=Path)
    a=vars(p.parse_args());globals()[a.pop('act')](**a)
