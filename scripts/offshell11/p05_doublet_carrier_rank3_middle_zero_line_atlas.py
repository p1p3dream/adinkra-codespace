"""Exact decision for mixed mismatch and finite line atlas at common middle zero."""
import argparse
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    _,ih=read('p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.json',
              '5ba8843bd5f473772f27c50906f8350dcb3964f1c35e5ee32e024fef7c94c4cf')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    m,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    Gi=mf(16,16,r['coframe_inverse'])
    mu=mf(2,2,r['right_middle_change']).to_Matrix()
    sf,_,_,refs=bind()
    u,v=s.symbols('u v')
    cases=[]; outer=[]; dets=[]; full=[]
    def poly(f,*var):
        return s.Poly(f,*var,domain=s.QQ_I)
    def ser(P):
        return [str(z) for z in P.all_coeffs()]
    for i,d in enumerate(sf):
        rec=m['individual'][i]
        B=mf(16,6,rec['base_cross_probes']).extract(list(range(14)),[2,3,4,5])
        for D in rec['visible_invisible_factor_coefficients']:
            mat=mf(3,14,D)*mf(14,6,rec['chiral_free_probes'])
            assert mat.extract([1],[2,3,4,5]).is_zero_matrix
        V=d['K'][1].extract(list(range(14)),list(range(2,18)))
        H=da(V)*d['Si']*B
        assert H.extract(list(range(4,12)),list(range(4))).is_zero_matrix
        outer.append(H.extract(list(range(4))+list(range(12,16)),list(range(4))))
        M=Gi*H
        assert M.extract(list(range(4,12)),list(range(4))).is_zero_matrix
        a0=M.extract(list(range(2*i,2*i+2)),list(range(4))).to_Matrix()
        d0=M.extract(list(range(12+2*i,14+2*i)),list(range(4))).to_Matrix()
        g=s.Matrix([[1,u]])
        pair=(g*a0).col_join(g*d0)
        rows=[poly(pair.extract([0,1],list(col)).det(),u) for col in combinations(range(4),2)]
        g1=poly(0,u); bez=[]; selected=[]
        for j,q in enumerate(rows):
            if q.is_zero:
                continue
            if g1.is_zero:
                g1=q.monic();bez=[poly(1/q.LC(),u)]
            else:
                z,y,h=g1.gcdex(q)
                if h.degree()==g1.degree():
                    continue
                g1=h;bez=[z*x for x in bez]+[y]
            selected.append((j,q))
            if g1.is_one:
                break
        assert g1.is_one and sum((a*q for a,(_,q) in zip(bez,selected)),poly(0,u)).is_one
        inf=a0[1,:].col_join(d0[1,:])
        assert inf.rank()==2
        cases.append(dict(isotype=TYPES[i],middle_to_outer_probe_map=entries(H),
                          finite_bezout=[dict(minor_index=j,minor=ser(q),weight=ser(a)) for a,(j,q) in zip(bez,selected)],
                          infinity_matrix=entries(dm(inf)),infinity_rank=2))
        slices=[([0,1],u),([2,3],v),([12,13],u),([14,15],v)]
        rr=[s.Matrix([[1,t]])*M.extract(ix,list(range(4))).to_Matrix() for ix,t in slices]
        E=rr[0].col_join(rr[1]).col_join(rr[2]).col_join(rr[3])
        full.append(E)
        dets.append(poly(E.det(method='domain-ge'),u,v).monic())
    assert outer[0].hstack(outer[1]).rank()==8

    # No common zeros on either infinite divisor, including their corner.
    for var,other in ((u,v),(v,u)):
        inf=[poly(s.expand(F.as_expr()).coeff(var,2),other) for F in dets]
        assert inf[0].gcd(inf[1]).is_one and all(F.degree()==2 for F in inf)
    gb=s.groebner([F.as_expr() for F in dets],v,u,domain=s.QQ_I).polys
    assert len(gb)==2
    aff,P0=gb
    assert aff.degree(v)==1 and aff.coeff_monomial(v)==1 and P0.degree(v)==0
    P=poly(P0.as_expr(),u); V=poly(-aff.as_expr().subs(v,0),u)
    assert P.degree()==8 and P.gcd(P.diff()).is_one and V.degree()<8
    for E,F in zip(full,dets):
        assert poly(F.as_expr().subs(v,V.as_expr()),u).rem(P).is_zero
        polys=[]
        for rr in combinations(range(4),3):
            for cc in combinations(range(4),3):
                minor=E.extract(list(rr),list(cc)).det(method='domain-ge')
                polys.append(poly(minor.subs(v,V.as_expr()),u).rem(P))
        p0=P
        for f in polys:
            p0=p0.gcd(f)
            if p0.is_one:
                break
        assert p0.is_one
    align=s.Matrix([[1,u]])*mu
    f=poly(align[0,0],u)*V-poly(align[0,1],u)
    aligned=P.gcd(f).monic();independent=P.exquo(aligned)
    assert aligned.degree()==independent.degree()==4
    rec=dict(schema='p05-rank-three-middle-zero-probe-line-atlas-v1',
        graph_atlas_sha256=rh,common_TN_intersection_sha256=ih,cross_pencil_sha256=ch,
        cross_pencil_matrix_sha256=mh,source=refs,mixed_mismatch_cases=cases,
        zero_middle_joint_probe_map_rank=8,
        zero_middle_rank_one_pair_resultant=ser(P),right_parameter=ser(V),
        aligned_factor=ser(aligned),independent_factor=ser(independent),
        infinity_excluded=True,both_probe_projection_matrices_rank_three_at_each_root=True,
        scope='closes (0,1)/(1,0) all cores; for (1,1) with common middle zero restricts graph-line pairs to eight finite points, with unique outer projected two-plane at each; does not certify full feasibility.')
    blob=(json.dumps(rec,indent=2)+'\n').encode();a.out.write_bytes(blob)
    print(sha256(blob).hexdigest())


if __name__=='__main__':
    main()
