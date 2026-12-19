"""Construct exact four-slot trace-free chiral lifts on shared internal support <=2."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


def witness(X,ids,T,p):
    # X is in actual 4x8 column order, not presumed spectator-contiguous.
    X0,X1=[X[:,i] for i in ids]
    S=X0.H.row_join(X1.H)
    f=S.rank()
    if f>2:
        return dict(internal_rank=f,decision='unbalanced impossible; balanced not tested')
    piv=S.rref()[1]
    V=S[:,list(piv)]
    for col in range(4):
        if V.cols==2:break
        W=V.row_join(s.eye(4)[:,col])
        if W.rank()==W.cols:V=W
    D=s.zeros(8,4)
    for k,g in enumerate(ids):
        for n,i in enumerate(g):
            for j in range(2):
                D[i,2*k+j]=V[n,j]
    y=s.Matrix([1,0,0,1]);bell=s.eye(4)-2*y*y.H
    J={1:-bell,2:s.diag(1,1,-1,-1),3:bell}[p]
    C=X*D*(D.H*D).inv()
    assert C*D.H==X
    L=(C*J.inv()).col_join(D)
    H=dm(L*J*L.H)
    assert H.extract(list(range(4)),list(range(4,12)))==dm(X)
    assert (T*flatten(H)).is_zero_matrix
    signature=inertia(H)['inertia']
    assert signature==[p,4-p,8]
    return dict(internal_rank=f,cross_rank=X.rank(),inertia=signature,actual_lift=entries(H))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    support,h=read('p05_doublet_carrier_exterior_signed_support-20261202.json',
                   'ae4d6793b2fe8e0f7b2ec9c0edbc775fc0f1e083486660ffddc010d85697e990')
    data,mh=read('p05_doublet_carrier_rank3_exterior_chiral_matrix-20261202.json',support['source_exterior_matrix_sha256'])
    tr,th=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',support['trace_source_sha256'])
    checks=[]
    V=s.Matrix([[1,s.I],[2,3],[s.I,1],[3,2]])
    for b,key in zip(data,['2,4','4,2']):
        T=mf(16,144,tr['blocks'][key]['partial_trace_operator'])
        ids=b['spectator_slices_on_bottom_eight']
        X=s.zeros(4,8)
        for k,g in enumerate(ids):
            for n,i in enumerate(g):
                X[2*k:2*k+2,i]=V.H[:,n]
        checks.append(dict(side=key,controls=[witness(X,ids,T,p) for p in [1,2,3]]))
    obj=dict(support_receipt_sha256=h,source_matrix_sha256=mh,source_trace_sha256=th,
             criterion='For capacity (3,1) or (1,3), existence in the isolated trace-free chiral completion is equivalent to f<=2. On f<=2, (2,2) works as well. Does not impose any other tensor equation.',checks=checks)
    blob=(json.dumps(obj,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
