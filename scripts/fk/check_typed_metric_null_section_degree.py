#!/usr/bin/env python3
"""Test whether the one-derivative metric certificate extends to a higher degree."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from solve_descendant_prolongations import add
from solve_trace_compensated_null_section import literal_a3


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("clifford","metric","linear_proof","output"):
        p.add_argument(n,type=Path)
    a=p.parse_args()
    rd=lambda p:json.loads(p.read_bytes())
    _,_,_,_,B,active=literal_a3(rd(a.clifford))
    met=rd(a.metric)
    proof=rd(a.linear_proof)["cases"][1]
    assert proof["quotient"] and not proof["rational_one_D_section"]
    left=[(label,Q(n,d)) for _,label,n,d in proof["obstruction"]]
    labels=[tuple(x) for x in met["h_component_labels"]]
    assert all(all(i>=2 for i in name) for (_,name,*_),_ in left)
    c3={}
    on_psi={}
    for (kind,name,*mask),weight in left:
        name=tuple(name)
        if name[0]==name[1]:
            add(on_psi,tuple(mask),-2*weight)
        if kind!="wedge":
            continue
        for col,terms in enumerate(met["typed_H_columns"]):
            for d,row,(rn,rd,im,id) in terms:
                if labels[row]!=name or d not in active or d in mask:
                    continue
                assert rn==0
                new=tuple(sorted((*mask,d),reverse=True))
                sign=(-1)**sum(i>d for i in mask)
                add(c3,(col,new),weight*Q(im,id)*sign*(B[d][d]//2))
    assert not on_psi
    first=min(c3) if c3 else None
    out={
        "schema":"11d-typed-null-metric-section-degree-diagnostic-v1",
        "proof_sha256":hashlib.sha256(a.linear_proof.read_bytes()).hexdigest(),
        "degree_one_inconsistency_persists_with_arbitrary_even_scalar":True,
        "scalar_pairing_residual_count":len(on_psi),
        "degree_three_pairing_residual_count":len(c3),
        "degree_three_countercheck":None if first is None else [first,c3[first].numerator,c3[first].denominator],
        "scope":"The stored degree-one functional has PBW support only at outputs of orders zero and two. A nonzero degree-three pairing prevents using it as an all-degree exclusion.",
    }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
