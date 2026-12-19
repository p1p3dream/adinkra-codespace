#!/usr/bin/env python3
"""Exact inner Fock degree 6/10 three-form couplings to the W65 gravitino."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import TARGET, add, weight_sum


def weight_engine():
    ch = [m for m in range(32) if m.bit_count() % 2 == 0]
    ix = {m: j for j,m in enumerate(ch)}
    sw = [tuple(1-2*((m >> i) & 1) for i in range(5)) for m in ch]
    vw = [tuple((2 if j % 2 == 0 else -2) if i == j//2 else 0
                for i in range(5)) for j in range(10)]
    sym = [(p, weight_sum(tuple(vw[i] for i in p)))
           for p in combinations_with_replacement(range(10), 2)]

    def mode(m, i, creation):
        if bool(m & (1 << i)) == creation:
            return m, 0
        return m ^ (1 << i), (-1)**((m & ((1 << i)-1)).bit_count())

    def spin_raise(r, j):
        k, sign = mode(ch[j], r if r < 4 else 3, False)
        p, second = mode(k, r+1 if r < 4 else 4, r < 4)
        return (ix[p], sign*second) if sign*second else (0,0)

    def vector_raise(r, j):
        if r < 4:
            if j == 2*(r+1):
                return 2*r,-1
            if j == 2*r+1:
                return 2*(r+1)+1,1
        elif j == 7:
            return 8,1
        elif j == 9:
            return 6,-1
        return 0,0

    def raise_tuple(r, state, spin):
        for i,j in enumerate(state):
            k,s = (spin_raise if spin else vector_raise)(r,j)
            if not s:
                continue
            u = state[:i]+(k,)+state[i+1:]
            if spin:
                if len(set(u)) < len(u):
                    continue
                s *= (-1)**sum(a>b for h,a in enumerate(u) for b in u[h+1:])
            yield tuple(sorted(u)),s

    systems = []

    def highest(degree, weight):
        basis = [(f,v) for f in combinations(range(16),degree)
                 for fw in (weight_sum(tuple(sw[i] for i in f)),)
                 for v,vw in sym if add(fw,vw) == weight]
        equations = defaultdict(lambda: defaultdict(int))
        for c,(f,(i,j)) in enumerate(basis):
            if i % 2 == 0 and j == i+1:
                equations[("trace",f)][c] += 1
            for r in range(5):
                for g,s in raise_tuple(r,f,True):
                    equations[(r,g,(i,j))][c] += s
                for v,s in raise_tuple(r,(i,j),False):
                    equations[(r,f,v)][c] += s
        dok = {(r,c):QQ(s) for r,row in enumerate(equations.values()) for c,s in row.items() if s}
        m = DomainMatrix.from_dok(dok,(len(equations),len(basis)),QQ)
        k = m.nullspace()
        assert k.shape[0] == 1 and not (m*k.transpose()).to_dok()
        raw = [Fraction(z) for z in k.to_Matrix().tolist()[0]]
        scale = next(z for z in reversed(raw) if z)
        systems.append({"degree":degree, "weight":weight, "columns":len(basis),
                        "rank":len(basis)-1, "nonzero_entries":len(dok)})
        return {key:x/scale for key,x in zip(basis,raw) if x}

    def dot(a,b):
        return sum(Fraction(1,1 if v[0] == v[1] else 2)*n*b.get((f,v),0)
                   for (f,v),n in a.items())

    def coupling(h,y,source_weight,target_weight,bits,create):
        j = ix[bits]
        assert add(source_weight,tuple((1 if create else -1)*z for z in sw[j])) == target_weight
        d = {(tuple(sorted(set(f) ^ {j})),v):(-1)**sum(j>i for i in f)*n
             for (f,v),n in h.items() if (j in f) != create}
        return dot(y,d)

    return systems, highest, dot, coupling


def overlaps():
    systems, highest, dot, coupling = weight_engine()
    h = highest(6,TARGET["three_form120"])
    nh = dot(h,h)
    rows = []
    for k,label,bits,create in (
            (5,"traceless144_minus",(1<<0)|(1<<3),False),
            (7,"traceless144_plus",(1<<1)|(1<<2),True)):
        y = highest(k,TARGET[label])
        p, ny = coupling(h,y,TARGET["three_form120"],TARGET[label],bits,create),dot(y,y)
        # Norm factor 7/5 for the positive A3 branch; the selected archived
        # product input projects with squared norm 2/14 to this source type.
        sq = Fraction(49,5)*p*p/(nh*ny)
        rows.append({"reduced_output_degree":5 if k == 5 else 9,
                     "computed_Fock_degree":k, "highest_overlap":str(p),
                     "target_norm_squared":str(ny), "unit_channel_norm_squared":str(sq)})
    return systems, nh, rows


def seal(w65, mixed, baseline):
    w,m,b = [json.loads(path.read_bytes()) for path in (w65,mixed,baseline)]
    assert b["source_sha256"]["w65"] == sha(w65)
    assert b["source_sha256"]["mixed_RS"] == sha(mixed)
    assert w["positive_W54_old_type_degrees"][1] == [2,6,10,14]
    assert w["positive_W54_old_type_degrees"][3] == [1,5,9,13]
    assert w["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"] == ["2","2","2"]
    assert m["normalized_old_threeform_RS_Gram_scalar"] == 14
    systems, norm, rows = overlaps()
    row_squares = [Fraction(row["unit_channel_norm_squared"]) for row in rows]
    assert row_squares == [Fraction(14,3), Fraction(5)]
    u = sum(row_squares)
    # Unit-source leakage determinant in the general case is
    # -14 + 28 Re(alpha) - (92/3)|alpha|^2 - 5u(1-|alpha|^2).
    det_upper = -14+Fraction(28**2,4*92)*3
    assert det_upper == Fraction(-175,23)
    # With the computed u, both the linear coefficient of Re(alpha)
    # and the coefficient of |alpha|^2 are positive. The maximum on
    # the closed unit disk is attained at alpha = 1.
    det_radial_coeff = 5*u-Fraction(92,3)
    assert det_radial_coeff > 0
    sharp_upper = -14-5*u+det_radial_coeff+28
    assert sharp_upper == Fraction(-50,3)
    return {
        "schema":"11d-W65-inner-threeform-real-pair-RS-v1",
        "source_sha256":{k:sha(p) for k,p in (("w65",w65),("mixed_RS",mixed),("outer_RS",baseline))},
        "highest_weight_systems":systems,
        "degree6_threeform_highest_norm_squared":str(norm),
        "inner_threeform_unit_channel_rows":rows,
        "total_inner_RS_row_norm_squared":str(u),
        "pure_inner_positive_RS_embedding_min_norm_squared":str(6+14/u),
        "pure_inner_negative_RS_embedding_min_norm_squared":str(5+14/u),
        "pure_inner_mixed_auxiliary_RS_determinant":str(-14-5*u),
        "mixed_auxiliary_RS_determinant_upper_bound_without_inner_rows":str(det_upper),
        "mixed_auxiliary_RS_determinant_sharp_upper_bound":str(sharp_upper),
        "nonshared_row_norm_squared_minimum":"10/3",
        "minimum_negative_RS_embedding_norm_squared_over_all_mixtures":5,
        "scope":"W65 timelike line: fixed metric vacuum pair; arbitrary real positive three-form mixtures across both allowed degree pairs; RS channels only"
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for field in ("w65","mixed","baseline","output"):
        p.add_argument(field,type=Path)
    a = p.parse_args()
    data = seal(a.w65,a.mixed,a.baseline)
    with a.output.open("x") as f:
        json.dump(data,f,indent=2,sort_keys=True)
        f.write("\n")
