#!/usr/bin/env python3
"""Complete positive metric Fock degrees for the W65 reduced gravitino test."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import TARGET
from seal_component_full32_w65_inner_threeform import weight_engine


def seal(w65, inner):
    old, a3 = (json.loads(p.read_bytes()) for p in (w65, inner))
    assert a3["source_sha256"]["w65"] == sha(w65)
    assert old["positive_W54_old_type_degrees"][0] == [0,4,8,12,16]
    assert old["positive_W54_old_type_degrees"][3] == [1,5,9,13]
    assert old["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"][0] == "2"
    systems, highest, dot, coupling = weight_engine()
    metric = TARGET["metric54"]
    h = {n:highest(n,metric) for n in (4,8)}
    stats = []
    for n,k,output,label,bits,create in (
        (4,5,5,"traceless144_minus",17,True),
        (4,3,13,"traceless144_plus",30,False),
        (8,9,9,"traceless144_minus",17,True),
    ):
        t = TARGET[label]
        y = highest(k,t)
        z = coupling(h[n],y,metric,t,bits,create)
        hs, ys = dot(h[n],h[n]),dot(y,y)
        # 6/2 is the inverse old product projection. The middle real
        # one-copy embedding has no 1/sqrt(2) degree-pair splitting.
        coeff = (3 if n == 4 else 6)*z*z/(hs*ys)
        stats.append({"input_degree":n, "computed_output_degree":k, "paired_output_degree":output,
                      "source_highest_norm_squared":str(hs),"target_highest_norm_squared":str(ys),
                      "highest_overlap":str(z),"unit_channel_norm_squared":str(coeff)})
    m5,m13,m9 = [Q(t["unit_channel_norm_squared"]) for t in stats]
    a1,a13 = Q(7,3), Q(10,3)
    a5,a9 = [Q(row["unit_channel_norm_squared"]) for row in a3["inner_threeform_unit_channel_rows"]]
    assert (m5,m13,m9,a5,a9)==(Q(15,8),Q(11,8),Q(4),Q(14,3),Q(5))
    # For T_A = k T_M let lambda = |k|^2. Both mixed A3 pairs
    # must be present, and the shared metric pair coefficient is b:
    # |alpha|^2/lambda=(m13/a13)|b|^2, |beta|^2/lambda=(m5/a5)|b|^2.
    p,q = m13/a13,m5/a5
    anorm,cnorm = a1*p,a9*q/m9
    lam = (1+anorm+cnorm)/(p+q)
    assert (p,q,anorm,cnorm,lam)==(Q(33,80),Q(45,112),Q(77,80),Q(225,448),Q(5521,1824))
    F_ratio_sq = Q(14,6)
    assert lam-F_ratio_sq==Q(1265,1824)
    maximum_metric_sq = max(1,m5+m13,m9)
    negative_branch_lower_bound = 6/maximum_metric_sq-1
    assert negative_branch_lower_bound==Q(1,2)
    return {
        "schema":"11d-W65-complete-even-supports-reduced-gravitino-gate-v1",
        "source_sha256":{"w65":sha(w65),"inner_threeform":sha(inner)},
        "highest_weight_systems":systems,
        "new_metric_rows":stats,
        "metric_channel_total_mode_norm_coefficients":["1",str(m5+m13),str(m9)],
        "norm_squared_ratio_at_any_rank_one_point":str(lam),
        "required_norm_squared_ratio_for_rank_one_old_compatibility":str(F_ratio_sq),
        "rank_one_ratio_mismatch":str(lam-F_ratio_sq),
        "necessary_negative_RS_squared_norm_lower_bound":str(negative_branch_lower_bound),
        "scope":"all W65 timelike old metric and positive three-form Fock supports; compatibility iff complex rank two; not Lorentz/null"
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for field in ("w65","inner","output"):
        p.add_argument(field,type=Path)
    a = p.parse_args()
    data = seal(a.w65,a.inner)
    with a.output.open("x") as f:
        json.dump(data,f,indent=2,sort_keys=True)
        f.write("\n")
