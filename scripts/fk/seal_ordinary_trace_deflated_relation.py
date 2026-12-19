#!/usr/bin/env python3
"""Bind the surviving trace combination and its off-cone ordinary descent obstruction."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np

from audit_p0_capture_and_weyl_scalar import DT
from replay_ordinary_null_weyl_dependencies import P,coefficient_bound,sha


def obj(f):
    return json.loads(f.read_text())


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("chart","joint","first_trace","trace","relation","weyl","fourform","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    r=obj(a.trace/"sealed.json")
    original=obj(a.first_trace)
    joint=obj(a.joint)
    assert joint["exact_rank"]==72 and r["detraised_full_Weyl_gauge_rank_lower_bound"]==3
    assert original["ordinary_highest_Weyl_zero_in_characteristic_zero"]
    plan=obj(a.chart)
    pairs={tuple(x["added_momentum"]) for x in plan["adjoint_reciprocal_route"]}
    assert pairs=={(0,0),(0,2),(2,2)} and r["cartesian_join_sha256"]==sha(a.chart)
    assert r["probe_sha256"]==sha(a.weyl)
    L1=0
    for j in (15,17):
        raw=a.trace/f"dep{j}/detraised.bin"
        assert sha(raw)==r["source_columns"][str(j)]["deflated_sha256"]
        w=np.memmap(raw,dtype=DT,mode="r")
        x=w["lo"].view("<i8")
        assert np.all(w["hi"]==np.where(x<0,np.uint64(2**64-1),np.uint64(0)))
        L1+=sum(abs(int(z)) for z in x)
    records={}
    specs=[("ordinary-weyl",a.weyl,"weyl",False),("literal-weyl",a.weyl,"weyl",True),
           ("ordinary-fourform",a.fourform,"four-form",False)]
    for label,route,sector,literal in specs:
        bound,common,n=coefficient_bound(route,L1,sector,literal)
        f=a.relation/label/"residual.jsonl"
        field=[json.loads(x) for x in f.read_text().splitlines()]
        assert [r["prime"] for r in field]==P
        assert all(r["routes"]==n and not r["errors"] and
                   r["kind"]==("literal-null-output" if literal else "ordinary-null-scalar-residual")
                   for r in field)
        counts=[sum(r["all_nonzero_rows_by_PBW_degree_0_32"]) for r in field]
        records[label]={"sha256":sha(f),"count_at_each_prime":counts,"numerator_bound":str(bound),
                        "common_denominator":common}
    assert not any(records["ordinary-weyl"]["count_at_each_prime"])
    assert not any(records["literal-weyl"]["count_at_each_prime"])
    assert all(records["ordinary-fourform"]["count_at_each_prime"])
    # The chosen Darboux chart uses q containing p10^2. In the PBW
    # degree-13 and degree-11 Weyl bands, I=(p0,p2) divides every
    # monomial twice through the added momentum pair. A nonzero q
    # multiple in I^2 would require a multiplier of momentum degree
    # at least two, not the available zero or one.
    assert [10,10,"-1/4"] in r["invariant_q"]
    result={"schema":"11d-frozen-ordinary-generic-after-trace-deflation-v1",
            "direct_null_rank":72,"deflated_trace_Weyl_rank_exact":3,
            "exact_global_Weyl_descent_inside_null_joint_kernel_dimension":2,
            "remaining_span_before_generic_matter":[
                [[q["column"],q["coefficient"],0] for q in original["verified_sources"]],[[15,-1,0],[17,1,0]]],
            "trace_direction_literal_Weyl_zero_globally":True,
            "trace_direction_global_four_form_descent_rejected":True,
            "generic_ordinary_joint_rank_lower_bound_on_constant_family":76,
            "possible_generic_joint_nullity_upper_bound":1,
            "g4_normalization":"On the p0,p1 plane e10 stays transverse and D*=D0+D15 has square 2i p0. Local scalar-gauge sections and the required on-gauge conformal leg extend across p1=0; cancel the common q factor before restricting.",
            "why_literal_Weyl_extends":"Covariance gives vanishing on the quadric. In the highest Weyl covector the two added momenta lie in I=(p0,p2); each band is in I^2. The quadratic q contains a term outside I, so I-order of a q multiple is that of the quotient. That quotient has degree zero or one in the two Weyl bands, hence is zero.",
            "uncompressed_residuals":records,"detraised_rank_receipt_sha256":sha(a.trace/"sealed.json"),
            "joint_receipt_sha256":sha(a.joint),"original_X5_Weyl_receipt_sha256":sha(a.first_trace),
            "scope":"Necessary generic ordinary strict descent for 77 fixed constant coefficients; a possible mixed last line is not yet solved. No change to the frozen obstructions to off-shell F/K."}
    with a.out.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print("Generic ordinary joint rank at least 76; exactly two directions after global Weyl in the null kernel.")


if __name__=="__main__":
    main()
