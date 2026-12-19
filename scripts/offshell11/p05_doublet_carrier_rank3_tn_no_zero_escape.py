"""Rule out zero chiral-free cross escape at core rank two on TN."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def get_rows(F,V):
    """Rows f_i with (s,t) f annihilating F^perp's target V(s,t)."""
    w=F*V
    rr=list(range(F.shape[1]))
    return (w.extract([1],[0,1]).transpose()*F.extract([0],rr)
            -w.extract([0],[0,1]).transpose()*F.extract([1],rr))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    q,h=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',
             'e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
    sf,T,N,refs=bind()
    F=T*N
    cases=[]; mid=[0,1]; out=[2,3,4,5]; rr=list(range(6))
    for side,d in enumerate(sf):
        rc=q['sides'][side]
        GG=[mf(6,6,x) for x in rc['unit_return_blocks']]
        W0,W1=[mf(3,6,m) for m in rc['invisible_coefficients_before_metric_weights']]
        Z=GG[1].extract(rr,mid).scalarmul(2*s.I)
        D=[]
        for j in (0,2):
            W=W0.extract([j],out).vstack(W1.extract([j],out)).scalarmul(s.Rational(1,4))
            D.append(GG[j].extract(rr,out)+Z*W)
        A,B=D
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        XY=A.hstack(-B).nullspace(divide_last=True).transpose()
        x=XY.extract(list(range(4)),[0,1]); y=XY.extract(list(range(4,8)),[0,1])
        assert x.rank()==y.rank()==2 and x.hstack(y).rank()==4 and A*x==B*y
        FA=A.transpose().nullspace(divide_last=True)
        FB=B.transpose().nullspace(divide_last=True)
        f=get_rows(FA,B*x);g=get_rows(FB,A*y)
        assert f.rank()==g.rank()==2
        K=[k*F for k in d['K']]; S=d['Si']
        Hmid=(da(K[1])*S*K[1]).scalarmul(s.Rational(1,2))
        H00=Hmid-da(K[0])*S*K[0]
        H02=-da(K[0])*S*K[2]
        H22=Hmid-da(K[2])*S*K[2]
        H=[f*H00*da(f),f*H02*da(g),g*da(H02)*da(f),g*H22*da(g)]
        C=mf(4,4,[[i,2*j+k,str(R.domain.to_sympy(v))]
                  for i,R in enumerate(H) for (j,k),v in R.to_dok().items()])
        det=C.det()
        assert det
        cases.append(dict(isotype=rc['isotype'],outer_maps=[entries(A),entries(B)],
                      intersection_preimage_basis=[entries(x),entries(y)],
                      annihilator_frames=[entries(f),entries(g)],
                      coefficient_matrix=entries(C),coefficient_inverse=entries(C.inv()),
                      determinant=str(C.domain.to_sympy(det))))
    data=dict(schema='p05-rank-three-tn-core-two-forced-probe-escape-v1',
              source_cross_split_sha256=h,**refs,cases=cases,
              conclusion='At fixed c=0 rank three, zero graph and total core rank two, each tensor must spend its single allowed cross escape on the six chiral-free probes.',
              scope='no all-rank-two-core or whole (0,0) exclusion; middle and outer escape orientations remain')
    b=(json.dumps(data,indent=2)+'\n').encode();a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
