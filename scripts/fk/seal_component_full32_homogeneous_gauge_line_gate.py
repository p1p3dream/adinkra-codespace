#!/usr/bin/env python3
"""Exact rank and moving-quotient controls for homogeneous-gauge fixed-line obstruction."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, Symbol


def seal(source):
    raw=source.read_bytes()
    data=json.loads(raw)["quotient_character_repair_with_intrinsic_old_raw_summands"]
    g=data["even"]["total_gauge_rank_at_timelike"]
    n=data["even"]["generic_timelike_quotient_dimension"]
    assert n==data["odd"]["generic_timelike_quotient_dimension"]
    assert g==19338 and n==2129920 and n>2*g
    s=Symbol("s")
    p=Matrix([1,s])
    proj=Matrix([[-s,1]])
    old=Matrix([0,1])
    assert proj*p==Matrix([[0]]) and proj*(old+p)==Matrix([[1]])
    projected=(proj.subs(s,0)*p.diff(s).subs(s,0))[0]
    motion=(proj.diff(s).subs(s,0)*p.subs(s,0))[0]
    assert (projected,motion)==(1,-1)
    return {"schema":"11d-fixed-W65-line-homogeneous-moving-gauge-lift-obstruction-v1",
            "source_sha256":sha256(raw).hexdigest(),
            "timelike_even_quotient_dimension":n,"timelike_actual_even_gauge_rank":g,
            "maximum_rank_of_required_boost_cross_identity":2*g,
            "rank_shortfall":n-2*g,"additional_gauge_directions_needed_at_least":n//2-g,
            "fixed_uniform_quotient_line_has_polynomial_raw_return_lift":False,
            "small_exact_pure_gauge_derivative_control":{"projected_raw_derivative":int(projected),
                                                       "moving_projection_derivative":int(motion),
                                                       "sum":int(projected+motion)}}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("gauge",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.gauge)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z)
