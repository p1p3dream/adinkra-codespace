"""Exact finite rank-four mixed-graph atlas with outer projection rank one."""
import argparse
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    r,rh=read('p05_doublet_carrier_rank4_mixed_tn_plane-20261202.json',
              '6fa498fd074f15cbefd6f4673806a143abf3dc91d0f9ba723b2acd09a9575fc8')
    q,qh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    Gi=mf(16,16,q['coframe_inverse'])
    sf,_,_,refs=bind()
    t=s.Symbol('t');pol=lambda a:s.Poly(a,t,domain=s.QQ_I)
    cases=[]
    for i,d in enumerate(sf):
        p0=w['individual'][i]
        B=mf(16,6,p0['base_cross_probes']).extract(list(range(14)),[0,1])
        pp=[]
        for a0,j in [(0,0),(2,12)]:
            F=da(d['K'][a0].extract(list(range(14)),list(range(2,18))))*d['Si']*B
            assert F.extract(list(range(4,12)),[0,1]).is_zero_matrix
            pp.append((Gi*F).extract([j+2*i,j+2*i+1],[0,1]))
        diff=pp[0]-pp[1]
        assert diff.det()
        X,Y=[mf(4,2,m).to_Matrix() for m in z['cases'][i]['intersection_preimage_basis']]
        slots=[]
        for slot in ('A','D'):
            T=mf(2,4,r['cases'][i]['probe_slot_'+slot]).to_Matrix()
            F0=(T*X*s.Matrix([1,t])).row_join(T*Y*s.Matrix([1,t]))
            P=pol(F0.det())
            assert P.degree()==2 and P.gcd(P.diff()).is_one
            C=P
            for f in F0:
                C=C.gcd(pol(f))
            assert C.is_one
            opp=sf[1-i]
            tb=mf(16,6,w['individual'][1-i]['base_cross_probes']).extract(list(range(14)),[0,1])
            a0,j=(0,0) if slot=='A' else (2,12)
            Fp=Gi*da(opp['K'][a0].extract(list(range(14)),list(range(2,18))))*opp['Si']*tb
            U=Fp.extract([j+2*i,j+2*i+1],[0,1])
            assert U.rank()==1
            Z=F0.row_join(U.to_Matrix())
            pp0=[pol(Z[:,cols].det()) for cols in combinations(range(4),2)]
            assert reduce(lambda a,b:a.gcd(b),[P]+pp0).is_one
            slots.append(dict(nonzero_slot=slot,projective_parameter_polynomial=list(map(str,P.monic().all_coeffs())),
                              graph_line_kernel_matrix=[[str(x) for x in row] for row in F0.tolist()],
                              infinity_excluded=True,rank_one_at_each_root=True,
                              partner_middle_probe_matrix=entries(U),
                              partner_augmented_rank_two_excluded=True))
        cases.append(dict(rank_one_side=TYPES[i],difference_matrix=entries(diff),
                          difference_det=str(diff.domain.to_sympy(diff.det())),slot_cases=slots))
    out=dict(schema='p05-rank-four-mixed-outer-one-finite-atlas-v1',rank_four_mixed_TN_two_plane_sha256=rh,
             graph_atlas_sha256=qh,tn_probe_maps_sha256=zh,cross_matrix_sha256=wh,source=refs,
             cases=cases,conclusion='Mixed original graph and outer rank one forces one vanishing physical slot, at most four finite (TN three-plane, graph-line) pairs per orientation, and both augmented ranks three.',
             scope='necessary probe conditions before core/metric; transverse TN addition and partner tensor remain')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
