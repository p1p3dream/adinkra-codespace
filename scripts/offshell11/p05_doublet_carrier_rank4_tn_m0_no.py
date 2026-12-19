"""Rank-four TN/m=0 exclusion using a bidegree-(2,2) coefficient certificate."""
import argparse
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_gauge_spin32 import s
from p05_doublet_uncontracted_active_dual_star import inertia


def full_bidegree(G):
    p=1009; I=next(x for x in range(p) if x*x%p==p-1)
    def red(q):
        rr=lambda d: int(d.numerator)*pow(int(d.denominator),-1,p)%p
        return (rr(q.x)+I*rr(q.y))%p
    mon=list(combinations_with_replacement(range(4),2))
    ix={m:i for i,m in enumerate(mon)}
    rows=[]
    for a in range(4):
        for b in range(4):
            for C in G:
                x=[0]*100
                for (i,j),c in C.to_dok().items():
                    x[10*ix[tuple(sorted((a,i)))]+ix[tuple(sorted((b,j)))]]=red(c)
                rows.append(x)
    R=np.array(rows,dtype=np.int64)
    orig=list(range(len(rows))); det=1
    for j in range(100):
        nz=np.flatnonzero(R[j:,j])
        assert len(nz)
        k=j+int(nz[0])
        if k!=j:
            R[[j,k]]=R[[k,j]]
            orig[j],orig[k]=orig[k],orig[j]
        z=int(R[j,j])
        det=det*z%p
        R[j]=R[j]*pow(z,-1,p)%p
        R[j+1:]=(R[j+1:]-R[j+1:,j,None]*R[j])%p
    assert det
    return dict(prime=p,image_of_i=I,exact_minor_rows=orig[:100],
                reduced_determinant=det,coefficient_shape=[144,100],exact_rank=100)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    _,bh=read('six-rank-four-tn-probe-atlas-20261202.json')
    sf,T,N,refs=bind();F=T*N
    rows=[]
    for i,d in enumerate(sf):
        A,B=[mf(6,4,z) for z in r['cases'][i]['outer_maps']]
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        K=[k*F for k in d['K']];Si=d['Si']
        assert (da(K[0])*Si*K[1]).is_zero_matrix and (da(K[2])*Si*K[1]).is_zero_matrix
        Hm=(da(K[1])*Si*K[1]).scalarmul(s.Rational(1,2))
        H00=Hm-da(K[0])*Si*K[0]
        H22=Hm-da(K[2])*Si*K[2]
        H02=-da(K[0])*Si*K[2]
        H=H00.hstack(H02).vstack(da(H02).hstack(H22))
        S=A.vstack(B).transpose().nullspace(divide_last=True)
        assert S.shape==(8,12) and (S*A.vstack(B)).is_zero_matrix
        Hs=S*H*da(S)
        assert inertia(Hs)['inertia']==[4,4,0]
        J=Hs.inv()
        Ts=[S*A.vstack(zeros(6,4)),S*B.vstack(zeros(6,4)),S*zeros(6,4).vstack(A)]
        G=[da(t)*J*u for t in Ts for u in Ts]
        rows.append(dict(isotype=TYPES[i],fixed_space=entries(S),fixed_form=entries(Hs),
                         isotropy_bilinears=[entries(k) for k in G],**full_bidegree(G)))
    r=dict(schema='p05-full-visible-four-TN-middle-probes-zero-excluded-v1',**refs,
           tn_chiral_free_maps_sha256=h,rank_four_TN_atlas_sha256=bh,cases=rows,
           conclusion='TN m=0 impossible at full visible rank four for fixed c=0. Covers both signatures and projective infinity.',
           scope='no nonzero original graph case decided')
    b=(json.dumps(r,indent=2)+'\n').encode();a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
