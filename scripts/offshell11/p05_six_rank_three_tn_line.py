"""Exact raw probe restrictions on a common TN line on an original rank-one side."""
import json
from sympy import I, Rational
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read


def main():
    split, h = read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',
                    'e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
    cases = []
    maps = []
    for side in split['sides']:
        g = [mf(6, 6, x) for x in side['unit_return_blocks']]
        w = [mf(3, 6, x) for x in side['invisible_coefficients_before_metric_weights']]
        mid, out = [0, 1], list(range(2, 6))
        coeff = [w[0].extract([j], out).vstack(w[1].extract([j], out)).scalarmul(Rational(1,4))
                 for j in (0, 2)]
        fixed_z = g[1].extract(range(6), mid).scalarmul(2*I)
        raw = [g[j].extract(range(6), out) for j in (0, 2)]
        S = raw[0].hstack(raw[1]).vstack(coeff[0].hstack(coeff[1]))
        assert S.shape == (8,8) and S.det()
        A,B = [src + fixed_z * dep for src,dep in zip(raw,coeff)]
        maps.append((A,B))
        assert A.rank() == B.rank() == 4
        N = A.hstack(-B).nullspace(divide_last=True).transpose()
        assert N.shape == (8,2)
        X,Y = [N.extract(range(i,i+4),[0,1]) for i in (0,4)]
        assert A*X == B*Y and X.hstack(Y).det()
        cases.append(dict(side=side['isotype'], outer_det=str(S.det()),
                          preimage_join_det=str(X.hstack(Y).det()), pencil_rank=4))
    (A,B),(C,D) = maps
    assert A == D and B == C and A.hstack(B).rank() == 6
    print(json.dumps(dict(source_sha256=h, sides=cases,
                          partner_maps_exactly_swapped=True, joined_rank=6), indent=2))


if __name__ == '__main__':
    main()
