#!/usr/bin/env python3
"""Exact B5 Hom inventory for the next homogeneous gravitino extraction."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

from seal_vector_hook_fourform_gate import multiplicity, weight_product

N=5
RHO=(9,7,5,3,1)
ZERO=(0,)*N


def sum_weights(values):
    return tuple(map(sum,zip(*values))) if values else ZERO


def wedge(weights,n):
    return Counter(sum_weights(x) for x in combinations(weights,n))


def sym(weights,n):
    return Counter(sum_weights(x) for x in combinations_with_replacement(weights,n))


def spin_form_highest(k):
    return tuple(3 if j<k else 1 for j in range(N))


def weyl_dimension(l):
    factors=[Fraction(a+b,b) for a,b in zip(l,RHO)]
    for i in range(N):
        for j in range(i+1,N):
            for sign in [-1,1]:
                factors.append(Fraction(l[i]+RHO[i]+sign*(l[j]+RHO[j]),RHO[i]+sign*RHO[j]))
    ans=Fraction(1)
    for x in factors:
        ans*=x
    assert ans.denominator==1
    return ans.numerator


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    spin=list(product((-1,1),repeat=N))
    vector=[ZERO]+[tuple(2*sgn*(j==i) for j in range(N)) for i in range(N) for sgn in [-1,1]]
    h=weight_product(Counter(spin),Counter(vector))-Counter(spin)
    assert sum(h.values())==320
    sd={j:wedge(spin,j) for j in range(6)}
    momenta={j:sym(vector,j) for j in range(3)}
    hosts={"H320":h,"Psi":Counter({ZERO:1}),"XiV":Counter(vector)}
    tab=[]
    def inventory(name,types,range_targets):
        rows={}
        for field,d,p in types:
            chars=weight_product(hosts[field],weight_product(sd[d],momenta[p]))
            expected={k:multiplicity(chars,spin_form_highest(k)) for k in range_targets}
            assert all(v>=0 for v in expected.values())
            rows[f"{field}_D{d}_p{p}"]={str(weyl_dimension(spin_form_highest(k))):v
                                        for k,v in expected.items()}
        tab.append((name,rows))
        return sum(sum(x.values()) for x in rows.values())
    potential=inventory("weight4_gravitino_potential",[
        ("H320",4,0),("H320",2,1),("H320",0,2),("Psi",3,0),("Psi",1,1)
    ],[0,1])
    gradient=inventory("weight2_spinor_gradient_ambiguity",[
        ("H320",2,0),("H320",0,1),("Psi",1,0)
    ],[0])
    variation=inventory("weight5_vector_parameter_gravitino_variation",[
        ("XiV",5,0),("XiV",3,1),("XiV",1,2)
    ],[0,1])
    var_gradient=inventory("weight3_vector_parameter_spinor_gradient",[
        ("XiV",3,0),("XiV",1,1)
    ],[0])
    # Match a previous independent inventory as a rank-layout control.
    old=inventory("weight2_gravitino_previous_calibration",[
        ("H320",2,0),("H320",0,1),("Psi",1,0)
    ],[0,1])
    assert old==10
    assert [weyl_dimension(spin_form_highest(k)) for k in range(5)]==[32,320,1408,3520,5280]
    report={
        "schema":"11d-weight4-gravitino-extraction-hom-inventory-v1",
        "scope":"Complexified Lorentz Hom dimensions. Basis realization and gauge rank still need coefficient checks in consistent spinor conventions.",
        "grading":"w(H)=0, w(Psi)=w(D)=1, w(p)=2; metric lift adds one unit",
        "operators":dict(tab),
        "weight4_potential_dimension":potential,
        "weight4_gradient_dimension":gradient,
        "weight4_nonzero_curl_operator_space_dimension":potential-gradient,
        "gauge_variation_potential_space_dimension":variation,
        "gauge_variation_gradient_space_dimension":var_gradient,
        "gauge_variation_curl_envelope_dimension":variation-var_gradient,
        "wedge_spinor_dimensions":{j:sum(rows.values()) for j,rows in sd.items()},
        "weight2_independent_count_calibration":old,
    }
    a.output.write_text(json.dumps(report,indent=2)+"\n")
    print(potential,gradient,potential-gradient,variation-var_gradient)


if __name__=="__main__":
    main()
