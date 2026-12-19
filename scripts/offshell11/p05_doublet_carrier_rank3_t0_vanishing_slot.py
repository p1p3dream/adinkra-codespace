"""Literal coefficient checks for a vanishing outer slot in (1,1), original t=0."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    r,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
             '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    t,th=read('p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.json',
              '5ba8843bd5f473772f27c50906f8350dcb3964f1c35e5ee32e024fef7c94c4cf')
    sf,_,_,refs=bind()
    x=list(range(4)); y=list(range(4,8)); rows=list(range(14))
    middle=[4,5]
    fi=mf(16,16,r['coframe_inverse']); mu=mf(2,2,r['right_middle_change'])
    checks=[]
    for i,d in enumerate(sf):
        top=[K.extract(x+y,list(range(2,18))) for K in d['K']]
        A=dm(s.SparseMatrix(4,16,{(k,k):1 for k in range(4)}))
        D=dm(s.SparseMatrix(4,16,{(k,12+k):1 for k in range(4)}))
        assert top[1]==D.vstack(-A)
        g=d['L'].extract([14,15],rows)
        q=[(g*K-z).extract([0,1],list(range(2,18))) for K,z in zip(d['K'],d['Z'])]
        adj=[fi*da(Q) for Q in q]
        M=adj[1].extract(middle,[0,1])
        assert M==(dm(s.eye(2)) if i==0 else mu)
        assert all(j in middle for (j,k),v in adj[1].to_dok().items() if v)
        assert all(j in [12+2*i,13+2*i] for (j,k),v in adj[2].to_dok().items() if v)
        assert all(j in [2*i,2*i+1] for (j,k),v in adj[0].to_dok().items() if v)
        assert q[0].extract([0,1],list(range(4,16))).is_zero_matrix
        assert q[2].extract([0,1],list(range(12))).is_zero_matrix
        assert d['K'][0].extract(list(range(8,14)),list(range(6,18))).is_zero_matrix
        assert d['K'][2].extract(list(range(8,14)),list(range(2,14))).is_zero_matrix
        S00=d['Si'].extract(x,x); S22=d['Si'].extract(y,y)
        S02=d['Si'].extract(x,y)
        assert d['Si'].extract(x+y,list(range(8,14))).is_zero_matrix
        assert inertia(S00)['inertia']==inertia(S22)['inertia']==[3,1,0]
        assert S02.det()
        checks.append(dict(isotype=TYPES[i],middle_change=entries(M),
                           top_cross_det=str(S02.domain.to_sympy(S02.det())),
                           top_inertias=[[3,1,0],[3,1,0]]))
    out=dict(schema='p05-rank-three-t0-vanishing-slot-s11-v1',
             source_atlas_sha256=h,source_TN_intersection_sha256=th,**refs,checks=checks,
             either_outer_slot_zero_common_middle_zero='excluded',
             one_outer_slot_zero_common_middle_nonzero='remaining slot D must have rank two, m belongs to row span D, and J has at most one negative direction',
             scope='necessary for (1,1) with t=0 on at least one side, not a partner core pass. Both slots nonzero and higher core ranks are untested.')
    b=(json.dumps(out,indent=2)+'\n').encode(); a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
