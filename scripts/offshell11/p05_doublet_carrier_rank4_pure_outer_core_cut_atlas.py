"""Exact projective hyperplane-cut strata of the fixed rank-two ambient difference."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from sympy.polys.groebnertools import groebner
from sympy.polys.rings import ring

from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    receipt, ph = read("p05_doublet_carrier_rank4_pure_outer_core_anchors_no-20261202.json",
                       "f2290a2fa50c4a5357208f063010338c6a1e2ee98137681e9dfc35dc1ed33cae")
    u = s.symbols("u")
    cases = []
    for case in receipt["cases"]:
        f = s.Poly.from_list(list(map(s.sympify, case["graph_factor"])), u, domain=s.QQ)
        if f.degree() == 2:
            rt = s.CRootOf(f, 0)
            assert s.discriminant(f.as_expr(), u) > 0
            K = s.QQ.algebraic_field(rt, s.I)
            gen, ii = K.from_sympy(rt), K.from_sympy(s.I)
            charpoly = list(map(str, K.mod.to_list()))
            w = s.symbols("w")
            ser = lambda z: list(map(str, z.to_list()))
            assert gen + ii == K.unit
            field = dict(generator="smaller real graph root plus i", minimal_polynomial=charpoly,
                         graph_expression=ser(gen), imaginary_expression=ser(ii))
        else:
            assert f.degree() == 1
            K = s.QQ_I
            gen, ii = K.from_sympy(-f.nth(0)/f.nth(1)), K.from_sympy(s.I)
            ser = lambda z: list(map(str, [K.to_sympy(z)]))
            field = dict(generator="i", minimal_polynomial=["1", "0", "1"])

        def val(coeffs):
            out = K.zero
            for x in coeffs:
                a, b = s.sympify(x).as_real_imag()
                out = out*gen+K.from_sympy(a)+ii*K.from_sympy(b)
            return out

        cut = case["exact_ambient_cut"]
        assert cut["baseline_difference_rank"] == 2

        def standard(seq, R):
            return groebner([z for z in seq if z], R)

        chart_records = []
        glue = []
        for j in (3, 4):
            R, *xs = ring("x0,x1,x2,x4" if j == 3 else "x0,x1,x2,x3", K, order="lex")
            z0,z1,z2,v = xs
            xx = xs[:]
            xx.insert(j, R.one)

            def minors(name):
                C = [[val(cc) for cc in row] for row in cut[name]]
                n = len(C[0])
                T = [[sum((xx[r] * C[5*k+r][c] for r in range(5)), R.zero)
                      for c in range(n)] for k in range(3)]

                def d2(x,y,a,b):
                    return T[x][a]*T[y][b]-T[x][b]*T[y][a]

                m1 = [a for row in T for a in row]
                m2 = [d2(x,y,a,b) for x,y in combinations(range(3),2) for a,b in combinations(range(n),2)]
                m3 = [T[0][a]*d2(1,2,b,c)-T[0][b]*d2(1,2,a,c)+T[0][c]*d2(1,2,a,b)
                      for a,b,c in combinations(range(n),3)]
                return (m1,m2,m3)

            mc = minors("common_kernel_basis")
            md = minors("difference_ambient_radical_basis")
            assert standard(mc[1], R) == [R.one]
            assert standard(md[0], R) == [R.one]
            sr = standard(md[1], R)
            assert len(sr) == 3 and sr[:2] == [z0,z1]
            L = sr[2]
            a0 = L.get((0,0,0,0), K.zero)
            a1 = L.get((0,0,0,1), K.zero)
            assert L == z2 + a0 + a1*v
            assert standard(md[2], R) == standard([a*b for a in sr for b in sr], R)
            sc = standard(mc[2], R)
            assert len(sc) == 4 and sc[:3] == sr
            b0 = sc[3].get((0,0,0,0), K.zero)
            b1 = sc[3].get((0,0,0,1), K.zero)
            assert sc[3] == v*v + b1*v + b0
            assert b0 and b1*b1-4*b0
            a = (a0, a1) if j == 3 else (a1,a0)
            glue.append((a,b1,b0))
            chart_records.append(dict(normalized_TN_covector=j, common_cut_rank_floor=2,
                                      radical_cut_rank_floor=1,
                                      radical_drop_ideal="(x0,x1,L); the 3-minor ideal is its square",
                                      linear_L=[ser(a0),ser(a1)],
                                      common_rank_two_quadratic=[ser(K.one),ser(b1),ser(b0)]))
        a,b1,b0 = glue[0]
        e,h1,h0 = glue[1]
        assert a == e and h1 == b1/b0 and h0 == K.one/b0
        cases.append(dict(graph_factor=case["graph_factor"], coefficient_field=field, charts=chart_records,
                          low_difference_line=dict(x0=0,x1=0,
                              L_coefficients_x2_x3_x4=[ser(K.one),ser(a[0]),ser(a[1])]),
                          common_kernel_dimension_seven_points=2))
    out = dict(schema="p05-full-visible-four-pure-outer-exact-core-difference-cut-atlas-v1",
               exact_ambient_factor_sha256=ph, cases=cases,
               outside_line=dict(common_cut_rank=3, radical_cut_rank=3, restricted_difference_rank=2),
               on_line_generic=dict(common_cut_rank=3, radical_cut_rank=1, restricted_difference_rank=0),
               two_distinguished_line_points=dict(common_cut_rank=2, radical_cut_rank=1,
                                                  restricted_factor_rank=1, restricted_difference_rank_upper_bound=1),
               scope="unreversed common kernel at the four pure-outer graph points; no metric or core feasibility conclusion on the line")
    data=(json.dumps(out, indent=2)+"\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
