#!/usr/bin/env python3
"""Stage the one-invertible-charge metric target in the literal Maxwell chart."""
import argparse
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from solve_descendant_prolongations import axpy
from stage_frozen_Maxwell_B5_frame import sha,FICK
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
from stage_frozen_Maxwell_weighted_rows import encode
from verify_primitive_curvature_local_resolution import clifford


def stage(fixture,prior,weight_bank,selector,out):
    assert sha(fixture)==FICK
    C=json.loads(fixture.read_text())
    sel=json.loads(selector.read_text())
    assert sel['all_metric_entries_checked_mod_gradient']==540672
    assert sel['covariant_selector'].startswith('D_alpha Riemann(h) + Riemann(')
    A=np.load(prior/'stage.npz')
    W=np.load(weight_bank)
    sw,vw,_,_,S,V,_=action_basis(C)
    assert np.array_equal(S,A['S'][...,0]+1j*A['S'][...,1])
    B=A['B'][...,0]+1j*A['B'][...,1]
    assert np.array_equal(B,B.T) and np.count_nonzero(B)==16 and not B.diagonal().any()
    assert all(not np.any(B[j]) for j,w in enumerate(sw) if w[3]==-1)
    qi,qj=map(int,np.argwhere(np.triu(B!=0))[0])
    q=S[:,qi]+S[:,qj]
    bb=2*B[qi,qj]
    assert abs(bb)==8192
    # Independently verify the bracket in the original Cartesian basis.
    raw=np.fromfile(prior/'raw-twoB.i16',dtype='<i2').reshape(32,32,2)
    R=raw[...,0]+1j*raw[...,1]
    assert np.array_equal(S.T@R@S,2*B)
    assert q.T@R@q==2*bb

    # gamma_metric from the published selector, with actual Cartesian
    # derivative coefficients. Each off-diagonal is stored once.
    charge={a:(d,z) for d,(a,z) in enumerate(C['C_inverse_columns'])}
    g=C['gamma_columns']
    M=np.zeros((11,32),dtype=np.complex128)
    for a in range(11):
        for t,(u,z) in enumerate(g[a]):
            h,x=charge[u]
            M[a,t]=q[h]*((-1 if a==0 else 1)*z*x)
    sym=tuple(combinations_with_replacement(range(11),2))
    vi=W['VI']; v=(vi[...,0]+1j*vi[...,1])/int(W['VI_div'])
    assert np.array_equal(v@V,np.eye(11))
    chart=[tuple(map(int,row)) for row in W['metric_chart_fields']]
    assert chart==[x for x in sym if 8 not in x] and len(chart)==55
    K=np.zeros((55,66),dtype=np.complex128)
    for n,(a,b) in enumerate(sym):
        K[:,n]=[v[x,a]*v[y,b]+(v[x,b]*v[y,a] if a!=b else 0) for x,y in chart]
    gamma=np.zeros((66,352),dtype=np.complex128)
    for u,(a,b) in enumerate(sym):
        gamma[u,b*32:(b+1)*32]+=M[a]
        gamma[u,a*32:(a+1)*32]+=M[b]
    G=K@gamma
    p=np.array([1 if a==7 else 1j if a==8 else 0 for a in range(11)])
    assert np.count_nonzero(v@p)==1 and (v@p)[8]!=0
    # A Rarita gauge variation contributes a pure metric gradient.
    assert not (G@np.kron(p[:,None],np.eye(32))).any()
    assert np.any(G)

    # The strict potential is psi = (WT-15) T T (D A3) / 540,
    # with the derivative spinor converted by the literal charge inverse.
    form3=tuple(sum(1<<a for a in t) for t in combinations(range(11),3))
    T=lambda x:clifford(g,x,False)
    U=lambda x:clifford(g,x,True)
    Q=np.zeros((352,5280),dtype=np.int32)
    for c,f in enumerate(form3):
        for u,(l,z) in enumerate(C['C_inverse_columns']):
            t=T(T({(f,l):z}))
            y=U(T(t));axpy(y,t,-15)
            for (m,j),v in y.items():
                assert m and not (m&(m-1)) and int(v)==v
                Q[(m.bit_length()-1)*32+j,32*c+u]=int(v)
    assert np.any(Q)
    # This is 2160 times the symmetrized source on the right of the
    # selector before applying the invertible charge and its sign.
    bank=G@Q
    p0,d0=encode(bank)
    L,dl=encode(q)
    out.mkdir(parents=True,exist_ok=True)
    f=out/'metric-selector-bank.npz'
    np.savez_compressed(f,precharge_numerators=p0,precharge_denominator=2160*d0,
         Q_cartesian_numerators=L,Q_cartesian_denominator=dl,Q_indices=np.array([qi,qj],dtype=np.uint8),
         actual_Q_square=np.array([int(bb.real),int(bb.imag)],dtype=np.int64),
         psi540=Q,metric_chart_fields=np.array(chart,dtype=np.uint8))
    receipt=dict(schema='11d-frozen-Maxwell-invertible-charge-literal-metric-target-v1',
         source='Apply the bank to literal Cartesian D A3. Then apply -Q/(Q^2) as PBW left action in the metric quotient.',
         Q_indices=[qi,qj],Q_square=[int(bb.real),int(bb.imag)],psi_columns=5280,
         metric_chart_rows=55,psi_nnz=int(np.count_nonzero(Q)),
         target_nnz=int(np.count_nonzero(bank)),gauge_gradient_spinors_checked=32,
         no_source_solve_claimed=True,input_sha256={a:sha(b) for a,b in (
             ('Clifford',fixture),('stage',prior/'stage.npz'),('weights',weight_bank),('selector',selector))},
         operand_sha256=sha(f))
    (out/'metric-selector-bank.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(receipt,flush=True)


def routes(fixture,weights,layout,bank,out):
    """Factor target readout as two literal PBW derivatives with an intervening bank."""
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets,buckets,rectang
    from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
    from evaluate_frozen_Maxwell_top_metric import wedge_sign
    W=np.load(weights); U=np.load(layout/'full-layout.npz')
    receipt=json.loads((bank/'metric-selector-bank.json').read_text())
    source=bank/'metric-selector-bank.npz'
    assert receipt['operand_sha256']==sha(source) and receipt['input_sha256']['weights']==sha(weights)
    F=np.load(source); sw,vw,*_=action_basis(json.loads(fixture.read_text()))
    fields=[tuple(map(int,x)) for x in F['metric_chart_fields']]
    assert np.array_equal(np.asarray(fields),W['metric_chart_fields'])
    T=halves(sw,16); mu=[sumw(vw,d) for d in fields]
    q=[int(i) for i in F['Q_indices']]
    s=F['actual_Q_square']
    assert not int(s[0]) and abs(int(s[1]))==8192
    B=U['bracket']
    assert abs(int(B[q[0],q[1]]))==4096 and int(s[1])==2*int(B[q[0],q[1]])
    partners=[[int(x) for x in np.flatnonzero(B[j])] for j in q]
    assert partners==[[q[1]],[q[0]]]
    degree={}
    coords=[]
    for k in range(32,13,-2):
        a=stage_coords(T,mu,k,(34-k)//2)
        degree[str(k)]=len(a)
        coords.append(a)
    out_keys=np.concatenate(coords)
    Y={}; flows=[]
    for u,(mm,ff) in enumerate(out_keys):
        m,h=int(mm),int(ff)
        for j,pp in zip(q,partners,strict=True):
            if m&(1<<j):
                w=m^(1<<j); val=wedge_sign(j,w)
                at=Y.setdefault((w,h),len(Y))
                flows.append((u,at,val,0))
            k=pp[0]
            if not m&(1<<k):
                w=m|(1<<k);val=wedge_sign(k,m)*(int(B[j,k])//4096)
                at=Y.setdefault((w,h),len(Y))
                flows.append((u,at,0,val))
    y=np.array(tuple(Y),dtype=np.uint32).reshape(-1,2)
    by=buckets(y); words=sorted(by)
    a=U['A3_rows']
    G,valid=rectang(arrow_buckets(a,words,B),3)
    J,Jv=rectang([by[x] for x in words],2)
    def rationals(k):
        v=W[k]
        return (v[...,0]+1j*v[...,1])/int(W[k+'_div'])
    bank=F['precharge_numerators']
    dense=bank[...,0].astype(np.complex128)+1j*bank[...,1]
    t=dense.reshape(55,165,32)
    SI,V3=rationals('SI'),rationals('V3')
    # Check that the Gaussian-dyadic rebase has a conservative integer
    # numerator bound below the precise range of binary64.
    sd,vd=int(W['SI_div']),int(W['V3_div'])
    assert sd>0 and vd>0 and not sd&(sd-1) and not vd&(vd-1)
    l1=lambda z:np.abs(z.real)+np.abs(z.imag)
    bound=int(l1(t).sum(axis=(1,2)).max())*int(l1(SI*sd).max())*int(l1(V3*vd).max())
    assert bound<2**53
    dense=np.einsum('hfu,fg,ku->hgk',t,V3,SI,optimize=True).reshape(55,5280)
    O,D=encode(dense)
    den=int(F['precharge_denominator'])*D
    out.mkdir(parents=True,exist_ok=True)
    f=out/'target-selector-routes.npz'
    np.savez_compressed(f,metric_coords=out_keys,precharge_coords=y,
         cartan_bank=O,cartan_denominator=str(den),charge_rows=np.array(flows,dtype=np.int32).reshape(-1,4),
         charge_square=s,source_words=a,precharge_by_word=J,precharge_by_word_valid=Jv,
         precharge_row_count=len(y),DA_inputs=G,DA_inputs_valid=valid)
    r=dict(schema='11d-frozen-Maxwell-metric-target-factorized-PBW-v1',
           metric_coordinates=len(out_keys),metric_coordinates_by_grade=degree,
           precharge_coordinates=len(y),first_charge_routes=int(valid.sum()),second_charge_routes=len(flows),
           exact_cartan_rebase_bound=bound,actual_metric_target_requires_source_witness=True,
           hashes=dict(fixture=sha(fixture),weights=sha(weights),full_layout=sha(layout/'layout.json'),
                       selector_bank=sha(source),routes=sha(f)))
    (out/'target-selector-routes.json').write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print(r,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--routes',action='store_true')
    for k in ('fixture','prior','weight_bank','selector','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    if a.routes:routes(a.fixture,a.prior,a.weight_bank,a.selector,a.out)
    else:stage(a.fixture,a.prior,a.weight_bank,a.selector,a.out)
