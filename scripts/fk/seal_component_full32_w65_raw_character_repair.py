#!/usr/bin/env python3
"""Exact nonnegative B5 completion retaining the intrinsic old raw summands."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from seal_component_full32_lorentz_character_gate import dim


def materialize(char):
    return [{"twice_highest_weight":w,"copies":n,"dimension":dim(w)}
            for w,n in sorted(char.items()) if n>0]


def size(char):
    return sum(n*dim(w) for w,n in char.items())


def seal(source):
    raw=source.read_bytes()
    data=json.loads(raw)
    old={
        "even":Counter({(0,0,0,0,0):1,(4,0,0,0,0):1,(2,2,2,0,0):1}),
        "odd":Counter({(1,1,1,1,1):1,(3,1,1,1,1):1}),
    }
    assert [size(old[k]) for k in ("even","odd")]==[231,352]
    output={}
    for k,oldg in zip(("even","odd"),(56,32)):
        info=data["by_parity"][k]
        raw_B=Counter({tuple(z["twice_highest_weight"]):z["coefficient"]
                        for z in info["B5_virtual_expansion"]})
        assert size(raw_B)==info["raw_dimension"]
        virtual=raw_B.copy()
        virtual.subtract(old[k])
        pos,neg=+virtual,-virtual
        assert all((pos[w]-neg[w])==virtual[w] for w in virtual)
        # In this class any alternative nonnegative positive/negative solution
        # differs by adding the same nonnegative B5 character to both.
        qdim=size(old[k])+size(pos)-size(neg)-oldg
        assert qdim==65*32768
        output[k]={"old_raw":materialize(old[k]),"auxiliary_raw":materialize(pos),
                   "auxiliary_gauge_character":materialize(neg),
                   "minimal_auxiliary_gauge_rank_with_actual_B5_character":size(neg),
                   "total_gauge_rank_at_timelike":oldg+size(neg),
                   "total_raw_dimension":size(old[k])+size(pos),
                   "generic_timelike_quotient_dimension":qdim}
    assert output["even"]["minimal_auxiliary_gauge_rank_with_actual_B5_character"]==19282
    assert output["odd"]["minimal_auxiliary_gauge_rank_with_actual_B5_character"]==32
    qdim=output["even"]["generic_timelike_quotient_dimension"]
    diff=qdim//2-output["even"]["total_gauge_rank_at_timelike"]
    assert diff==1045622
    return {"schema":"11d-W65-complex-B5-raw-and-moving-gauge-character-completion-v1",
            "fixed_W65_raw_gate_sha256":sha256(raw).hexdigest(),
            "quotient_character_repair_with_intrinsic_old_raw_summands":output,
            "projected_B_derivative_rank_sum_lower_bound_at_minimum_gauge_rank":diff,
            "scope":"complex Lorentz field/gauge presentation at nonnull momentum; no global Q, action or null Euler claim"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("raw_gate",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.raw_gate)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print({k:({q:v[q] for q in ("total_gauge_rank_at_timelike","total_raw_dimension")})
           for k,v in z["quotient_character_repair_with_intrinsic_old_raw_summands"].items()},
          z["projected_B_derivative_rank_sum_lower_bound_at_minimum_gauge_rank"])
