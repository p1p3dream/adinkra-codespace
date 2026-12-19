"""Exact t=0 exclusions for the (0,1)/(1,0) atlas, not saturated cases."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_gauge_spin32 import eye, s
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


def selector(rows):
    return dm(s.SparseMatrix(len(rows),16,{(i,j):1 for i,j in enumerate(rows)}))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    Gi=mf(16,16,r['coframe_inverse'])
    sf,_,_,refs=bind()
    x,y=list(range(4)),list(range(4,8))
    sa,sb,sc,sd=[selector(list(range(4*j,4*j+4))) for j in range(4)]
    checks=[]
    for i,d in enumerate(sf):
        AA=da(Gi.extract(list(range(2*i,2*i+2)),list(range(4))))
        DD=da(Gi.extract(list(range(12+2*i,14+2*i)),list(range(12,16))))
        slots=[V.extract(list(range(14)),list(range(2,18))) for V in d['K']]
        # The top row groups of the two outer channels, and the top
        # part (D,-A) of the middle. Bottoms depend only on A and D
        # in the corresponding outer channels.
        assert slots[0].extract(x,list(range(16)))==(sb if i==0 else sc)
        assert slots[0].extract(y,list(range(16))).is_zero_matrix
        assert slots[2].extract(y,list(range(16)))==(sc if i==0 else sb)
        assert slots[2].extract(x,list(range(16))).is_zero_matrix
        assert slots[1].extract(x+y,list(range(16)))==sd.vstack(-sa)
        assert slots[0].extract(list(range(8,14)),list(range(4,16))).is_zero_matrix
        assert slots[2].extract(list(range(8,14)),list(range(12))).is_zero_matrix
        graph=d['L'].extract([14,15],list(range(14)))
        q=[(graph*K-Z).extract([0,1],list(range(2,18))) for K,Z in zip(d['K'],d['Z'])]
        assert q[0].extract([0,1],list(range(4)))*AA==dm(eye(2))
        assert q[2].extract([0,1],list(range(12,16)))*DD==dm(eye(2))
        assert q[0].extract([0,1],list(range(4,16))).is_zero_matrix
        assert q[2].extract([0,1],list(range(12))).is_zero_matrix
        assert d['Si'].extract(x+y,list(range(8,14))).is_zero_matrix
        H00=d['Si'].extract(x,x)
        H22=d['Si'].extract(y,y)
        H02=d['Si'].extract(x,y)
        assert inertia(H00)['inertia']==inertia(H22)['inertia']==[3,1,0]
        assert H02.det()
        c=da(DD)*H02*AA
        parts=(da(DD)*H00*DD,da(AA)*H22*AA,c,da(c))
        C=mf(4,4,[[k,2*p+q,str(R.domain.to_sympy(v))]
                  for k,R in enumerate(parts) for (p,q),v in R.to_dok().items()])
        assert C.det()
        checks.append(dict(rank_one_side=TYPES[i],A_direction=entries(AA),D_direction=entries(DD),
                           bidegree_matrix=entries(C),bidegree_inverse=entries(C.inv()),
                           determinant=str(C.domain.to_sympy(C.det()))))
    out=dict(schema='p05-t0-mixed-mismatch-outer-support-exclusions-v1',atlas_sha256=h,**refs,
             proven='(0,1)/(1,0), t=0 on the rank-one side: independent outer covectors impossible for any J; if either outer slot vanishes, only (2+,1-) remains and the metric restriction to the other slot kernel must be singular.',
             checks=checks,scope='the rank-zero partner graph is used, but not its core cap; dependent nonzero outer covectors and (1,1) are unresolved')
    b=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
