#!/usr/bin/env python3
"""Odd-parity boost budget for the exact W65 auxiliary-even height shift."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, diag, eye, zeros

from seal_component_euler_action_signature import sha


def odd_control():
    i = eye(2)
    t = Matrix(((0,-1),(1,0)))
    # F is the return into odd; use the parity-swapped Clifford pair.
    F, B = (i,-t), (i,t)
    f, b = (zeros(2),diag(2,0)), (zeros(2),diag(0,2))
    k = Matrix(((0,1),(1,0)))
    for a in (0,1):
        for c in (0,1):
            odd = f[a]*B[c]+F[a]*b[c]+f[c]*B[a]+F[c]*b[a]
            even = b[a]*F[c]+B[a]*f[c]+b[c]*F[a]+B[c]*f[a]
            assert odd==even==2*k[a,c]*i
    L=F[0]*B[1]
    assert L**2==-i
    good=f[0]*B[1]+f[1]*B[0]+L*f[0]*B[0]-L*f[1]*B[1]
    wrong=f[0]*B[1]+f[1]*B[0]+L*f[0]*B[0]+L*f[1]*B[1]
    assert good==2*i and wrong!=2*i
    W=Matrix((1,0))
    assert Matrix.hstack(W,L*W).rank()==2
    return {"odd_quotient_rank":2,"return_derivative_common_image_rank":1,
            "twisted_span_rank":2,"wrong_sign_mutation_rejected":True}


def seal(boost, minimum):
    bg, gm = (json.loads(p.read_bytes()) for p in (boost, minimum))
    n, n_odd = bg["timelike_free_quotient_even_odd"]
    assert n==n_odd==2129920
    # Metric (scalar plus traceless) and three-form in the old even quotient.
    old_free=1+54+120
    min_even=gm["by_parity"]["even"]
    assert n-min_even["target_dimension"]==old_free
    gauge_odd=gm["by_parity"]["odd"]["minimum_total_timelike_gauge_rank"]
    assert gauge_odd==64
    checks=bg["boost_axis_nonzero_charge_controls"]
    assert len(checks)==10
    for row in checks:
        u=2*row["off_diagonal_half_translation"]
        v=row["kappa_bb_minus_aa"]
        assert u*u+v*v==row["invertibility_factor"]>0
    lead=bg["literal_raised_auxiliary_even_line_tail_failure"]
    assert lead["unchanged_tail_diagonal_anticommutator"]==-2
    upper=2*(gauge_odd+2*old_free)
    need=n//2-2*old_free
    assert upper==828 and need==1064610 and n-upper==2129092
    return {
        "schema":"11d-W65-exact-raised-even-line-odd-boost-budget-v1",
        "source_sha256":{"boost":sha(boost),"minimum_gauge":sha(minimum)},
        "odd_timelike_quotient_rank":n,"actual_odd_gauge_rank":gauge_odd,
        "positive_degree_F_support_dimension":old_free,
        "maximum_projected_positive_degree_derivative_rank_sum":2*old_free,
        "maximal_odd_cross_identity_rank":upper,
        "odd_cross_identity_rank_shortfall":n-upper,
        "minimum_required_odd_gauge_rank_with_this_line":need,
        "frozen_tail_coefficient_before_any_counterterm":lead["unchanged_tail_diagonal_anticommutator"],
        "detected_spatial_axes":len(checks),"parity_swapped_exact_control":odd_control(),
        "scope":"literal auxiliary-even raised W65 quotient line in fixed split frames, homogeneous actual gauge images, finite Lorentz raw spaces; no general changed-jet or ray-varying-gauge exclusion"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("boost","minimum","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.boost,a.minimum)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
