"""Exclude total four, visible three when both original graph mismatches vanish."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    bg,bh=read('p05_doublet_carrier_rank4_graph_budgets-20261202.json',
             '2c3cea882e2ed8811235087dfd035fc51a141a73db5f544b7b5525c559fa672f')
    t,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
             '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    z,zh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',t['source_cross_split_sha256'])
    cases=[]; x=s.Symbol('x')
    pol=lambda v:s.Poly(v,x,domain=s.QQ_I)
    ser=lambda v:[str(t) for t in v.all_coeffs()]
    for a0,b0 in zip(t['cases'],z['sides']):
        assert a0['isotype']==b0['isotype']
        A,B=[mf(6,4,m).to_Matrix() for m in a0['outer_maps']]
        Cs=[mf(3,6,m) for m in b0['invisible_coefficients_before_metric_weights']]
        # Each channel maps the two invisible entries by a scalar on
        # every consecutive pair. Then delta Z k=0 kills all corrections.
        for j in range(3):
            matrix=Cs[0].extract([j],[0,2,4]).vstack(Cs[1].extract([j],[1,3,5]))
            assert matrix.extract([0],[0,1,2])==matrix.extract([1],[0,1,2])
            assert Cs[0].extract([j],[1,3,5]).is_zero_matrix
            assert Cs[1].extract([j],[0,2,4]).is_zero_matrix
        assert Cs[0][1,0].element and Cs[1][1,1].element
        def block(k):
            E=s.diag(k,k)
            return (A*E).row_join(B*E)
        pols=[]
        for rr in combinations(range(6),4):
            pols.append((rr,pol(block(s.Matrix([1,x])).extract(rr,list(range(4))).det(method='domain-ge'))))
        g=pol(0); w=[]; used=[]
        for rr,f in pols:
            if f.is_zero:
                continue
            if g.is_zero:
                g=f.monic();w=[pol(1/f.LC())]
            else:
                a1,b1,h1=g.gcdex(f)
                if g.degree()==h1.degree():
                    continue
                g=h1;w=[a1*v for v in w]+[b1]
            used.append((rr,f))
            if g.is_one:
                break
        assert g.is_one and sum((c*f for c,(_,f) in zip(w,used)),pol(0)).is_one
        infinity=dm(block(s.Matrix([0,1])))
        assert infinity.rank()==4
        rr=list(infinity.transpose().rref(method='GJ')[1])
        minor=infinity.extract(rr,list(range(4)))
        cases.append(dict(isotype=a0['isotype'],affine=[
            dict(rows=rr,polynomial=ser(f),bezout_weight=ser(c)) for c,(rr,f) in zip(w,used)],
            infinity_basis=entries(infinity),infinity_rows=rr,
            infinity_minor=str(minor.domain.to_sympy(minor.det()))))
    out=dict(schema='p05-total-four-visible-three-double-zero-exclusion-v1',rank_four_preflight_sha256=bh,
             tn_projective_maps_sha256=th,tn_split_sha256=zh,cases=cases,
             conclusion='Total rank four / visible rank three cannot have both original graph mismatches zero for fixed c=0. Exactly one pair active, other side mismatch positive, remain.',
             scope='no claim about visible ranks two or four, or active zero / inactive nonzero graphs')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
