"""Trapped generalized roots for the inverse metric at small graph/core rank."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_rank3_saturated import hblocks
from p05_doublet_carrier_spin4_complement_extended16 import bind, entries
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def probe(L,G,v,a,b):
    E=dm(s.diag(v,v,v))
    N=(L*E).nullspace(divide_last=True).transpose()
    k=N.shape[1]
    W=da(N)*dm(s.diag(s.Rational(1,4),s.Rational(1,2),s.Rational(1,4)))*N
    H=da(N)*da(E)*G*E*N
    assert W==da(W) and W.det().x>0 and H==da(H) and k>=2
    t=s.Symbol('lambda')
    pol=s.Poly((t*W.to_Matrix()-H.to_Matrix()).det(method='domain-ge'),t,domain=s.QQ)
    r=pol.real_roots(multiple=True)
    assert len(r)==k
    lo=r[k-b-1] if b<k else None
    hi=r[a] if a<k else None
    if lo is not None and hi is not None and bool(lo>hi):
        return dict(dimension=k,coefficients=list(map(str,pol.all_coeffs())),
                    status='inconsistent',lower=lo,upper=hi)
    status='fixed' if lo is not None and hi is not None and bool(lo==hi) else 'interval'
    return dict(dimension=k,coefficients=list(map(str,pol.all_coeffs())),
                status=status,lower=lo,upper=hi)


def recover_small(L,G,a,b):
    if L.rank()>1:
        raise ValueError('only mismatch zero or one')
    if not (0<=a and 0<=b and 2*L.rank()+a+b<=4):
        raise ValueError('inertia outside the bordered rank budget')
    e=[s.eye(3)[:,i] for i in range(3)]
    V=e+[e[i]+e[j] for i,j in ((0,1),(0,2),(1,2))]+[e[i]+s.I*e[j] for i,j in ((0,1),(0,2),(1,2))]
    rr=[probe(L,G,v,a,b) for v in V]
    if any(z['status']=='inconsistent' for z in rr):
        return None,rr
    if any(z['status']!='fixed' for z in rr):
        return None,rr
    z=[a['lower'] for a in rr]
    X=s.diag(*z[:3])
    for p,(i,j) in enumerate(((0,1),(0,2),(1,2))):
        X[i,j]=(z[3+p]-z[i]-z[j]-s.I*(z[6+p]-z[i]-z[j]))/2
        X[j,i]=s.conjugate(X[i,j])
    return X,rr


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    _,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
        '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    _,qh=read('p05_doublet_carrier_rank3_tn_outer_floor-20261202.json',
        '1907b3a33cddba836fadfeedb57a9514398bc2e36caeb36ed199a69ef3a41051')
    sf,T,N,refs=bind()
    F=T*N
    equality=[]
    for d in sf:
        V=[K*F for K in d['K']]
        g=[da(K)*d['Si']*K for K in V]
        cross=da(V[0])*d['Si']*V[2]
        assert (da(V[0])*d['Si']*V[1]).is_zero_matrix
        assert (da(V[2])*d['Si']*V[1]).is_zero_matrix
        equality.append((g,cross))
    G1,c1=equality[0];G2,c2=equality[1]
    assert G2==G1[::-1] and c2==da(c1)

    X0=s.Matrix([[2,1+s.I,0],[1-s.I,0,s.I],[0,-s.I,3]])
    X=dm(X0)
    L1=dm(s.SparseMatrix(2,9,{(0,0):1,(0,4):1,(0,8):s.I}))
    L0=dm(s.zeros(2,9))
    q=dm(s.SparseMatrix(9,1,{(0,0):1,(6,0):2,(5,0):s.I}))
    r=dm(s.SparseMatrix(9,1,{(2,0):1,(7,0):1}))
    Z=q*da(q); Y=r*da(r)
    cases=[]
    for name,L,C,pos,neg in [('one_graph_positive_core',L1,Z,1,0),
                              ('one_graph_negative_core',L1,-Z,0,1),
                              ('zero_graph_mixed_core',L0,Z-Y,1,1),
                              ('zero_graph_positive_core',L0,Z+Y,2,0)]:
        ans,rr=recover_small(L,hblocks(X)-C,pos,neg)
        assert ans==X0 and all(a['status']=='fixed' for a in rr)
        cases.append(dict(case=name,trace_metric=entries(X),probe_dimensions=[z['dimension'] for z in rr]))
    record=dict(schema='p05-rank-three-small-defect-metric-v1',atlas_sha256=h,**refs,
          double_zero_outer_floor_sha256=qh,
          double_zero_tensor_cores_are_related_by_outer_channel_swap=True,
          double_zero_total_core_rank_two_forces_middle_zero_and_X_from_middle=True,
          cases=cases,scope='exact inverse-metric candidate readout for low defects; nine probes still require full compressed core, signature, partner cap, and cross checks')
    data=(json.dumps(record,indent=2)+'\n').encode(); a.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=='__main__':
    main()
