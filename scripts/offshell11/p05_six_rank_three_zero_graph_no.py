"""Certify the constant matrices in the whole-(0,0) rank-three obstruction."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,entries,mf
from p05_doublet_carrier_spin4_returns import da,read


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    square,sh=read('p05_doublet_carrier_rank3_probe_square-20261202.json',
                   'cd29bf17817825413221d2ccbcef741ccfe4e58f89964e40ae467b5a27e534e5')
    curve,ch=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',square['source_forced_escape_sha256'])
    split,bh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',curve['source_cross_split_sha256'])
    sf,T,N,refs=bind();F=T*N;cases=[]
    for side,(d,co,raw) in enumerate(zip(sf,curve['cases'],split['sides'])):
        mid=[0,1];out=[2,3,4,5];all6=list(range(6))
        U=[mf(6,6,z) for z in raw['unit_return_blocks']]
        weights=[mf(3,6,z) for z in raw['invisible_coefficients_before_metric_weights']]
        Z0=U[1].extract(all6,mid).scalarmul(2*s.I)
        AB=[]
        for i in (0,2):
            assert U[i].extract(all6,mid).is_zero_matrix
            assert all(w.extract([i],mid).is_zero_matrix for w in weights)
            coeff=weights[0].extract([i],out).vstack(weights[1].extract([i],out)).scalarmul(s.Rational(1,4))
            AB.append(U[i].extract(all6,out)+Z0*coeff)
        assert U[1].extract(all6,out).is_zero_matrix
        for k,w in enumerate(weights):
            assert w.extract([1],out).is_zero_matrix
            assert w.extract([1],mid)==mf(1,2,[[0,k,'I']])
        A,B=AB
        assert [entries(a) for a in AB]==co['outer_maps']
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        x,y=[mf(4,2,z) for z in co['intersection_preimage_basis']]
        assert A*x==B*y and x.hstack(y).rank()==4
        f,g=[mf(2,6,z) for z in co['annihilator_frames']]
        assert f.rank()==g.rank()==2 and (f*A).is_zero_matrix and (g*B).is_zero_matrix
        # eta^T f Bx eta and eta^T g Ay eta must vanish identically.
        for m in (f*B*x,g*A*y):
            assert (m+m.transpose()).is_zero_matrix
        Ks=[k*F for k in d['K']]; Si=d['Si']; A0,M0,B0=Ks
        assert (da(A0)*Si*M0).is_zero_matrix and (da(B0)*Si*M0).is_zero_matrix
        half=(da(M0)*Si*M0).scalarmul(s.Rational(1,2))
        form=[f*(half-da(A0)*Si*A0)*da(f), -f*da(A0)*Si*B0*da(g),
              -g*da(B0)*Si*A0*da(f), g*(half-da(B0)*Si*B0)*da(g)]
        Q=mf(4,4,[[i,2*j+k,str(a.domain.to_sympy(z))] for i,a in enumerate(form) for (j,k),z in a.to_dok().items()])
        assert Q==mf(4,4,co['coefficient_matrix']) and Q.det()
        cases.append(dict(side=raw['isotype'],preimage_sum_rank=x.hstack(y).rank(),
                          projective_pairing_matrix=entries(Q),det=str(Q.domain.to_sympy(Q.det()))))
    result=dict(source_probe_square=sh,source_curve=ch,source_cross_split=bh,source_bind=refs,cases=cases,
                conclusion='With both original mismatches zero: raw middle rank 1 and 2 contradict the raw combined rank cap; rank 0 forces raw outer rank two. Vanishing of the compressed core on the enlarged kernel forces middle zero and the four outer pairings, whose coefficient matrix is invertible. No original core-rank or signature restriction.')
    blob=(json.dumps(result,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
