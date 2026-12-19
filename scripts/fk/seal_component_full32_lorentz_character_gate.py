#!/usr/bin/env python3
"""Exact B5 character positivity test of the W65 fixed raw field inventory."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import ZERO,add,convolve,weight_sum

RHO=(9,7,5,3,1)  # doubled B5 rho


def dim(lam):
    q=add(lam,RHO)
    d=Fraction(1)
    for i in range(5):
        d*=Fraction(q[i],RHO[i])
    for i,j in combinations(range(5),2):
        d*=Fraction((q[i]-q[j])*(q[i]+q[j]),(RHO[i]-RHO[j])*(RHO[i]+RHO[j]))
    assert d.denominator==1 and d>0
    return int(d)


def seal(w65):
    line=json.loads(w65.read_bytes())
    assert line["real_multiplicity"]==65 and line["generic_line_even_odd"]==[32768*65]*2
    all_signs=list(product((-1,1),repeat=5))
    spin_plus=[w for w in all_signs if prod(w)==1]
    vector=[tuple(2*s if j==i else 0 for j in range(5)) for i in range(5) for s in (-1,1)]
    vc=Counter(vector)
    scalar=Counter({ZERO:1})
    sym=Counter(weight_sum(w) for w in combinations_with_replacement(vector,2))
    adj=Counter(weight_sum(w) for w in combinations(vector,2))
    # Sym^2(V10)=1+54, no double-count of the trace.
    m=vc+sym
    tails=[scalar+vc+adj,Counter(all_signs)]
    assert sum(m.values())==65 and [sum(x.values()) for x in tails]==[56,32]
    fock=[Counter(),Counter()]
    for k in range(17):
        fock[k%2].update(weight_sum(w) for w in combinations(spin_plus,k))
    assert [sum(x.values()) for x in fock]==[32768,32768]
    raw=[convolve(c,m)+g for c,g in zip(fock,tails)]

    weyl=[]
    for perm in permutations(range(5)):
        perm_sign=(-1)**sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        for signs in all_signs:
            weyl.append((tuple(RHO[i]-signs[i]*RHO[perm[i]] for i in range(5)),
                         perm_sign*prod(signs)))
    assert len(weyl)==3840 and len({w for w,_ in weyl})==3840

    def highest_coeff(char,lam):
        return sum(s*char[add(lam,v)] for v,s in weyl)

    # These three exact controls exercise integer, spinor and exterior B5 weights.
    controls={
        "vector11":highest_coeff(scalar+vc,(2,0,0,0,0)),
        "spin32":highest_coeff(Counter(all_signs),(1,1,1,1,1)),
        "adjoint55":highest_coeff(vc+adj,(2,2,0,0,0)),
    }
    assert controls=={"vector11":1,"spin32":1,"adjoint55":1}

    rows={}
    for r,char in enumerate(raw):
        assert all(all(i%2==r for i in w) for w in char)
        # Weyl-invariance generator checks: adjacent permutations and a single sign reflection.
        for w,n in char.items():
            assert char[w[:-1]+(-w[-1],)]==n
            for i in range(4):
                assert char[w[:i]+(w[i+1],w[i])+w[i+2:]]==n
        bound=max(w[0] for w in char)
        weights=list(combinations_with_replacement(range(r,bound+1,2),5))
        out=[]
        for weight in weights:
            lam=tuple(reversed(weight))
            n=highest_coeff(char,lam)
            if n:
                out.append({"twice_highest_weight":lam,"coefficient":n,"dimension":dim(lam)})
        raw_dim=sum(char.values())
        assert sum(a["coefficient"]*a["dimension"] for a in out)==raw_dim
        rows["odd" if r else "even"]={
            "support_weights":len(char),"raw_dimension":raw_dim,
            "maximum_twice_e1":bound,"dominant_weights_checked":len(weights),
            "B5_virtual_expansion":out}
    neg=[(x["twice_highest_weight"],x["coefficient"],x["dimension"])
         for x in rows["even"]["B5_virtual_expansion"] if x["coefficient"]<0]
    assert neg==[((6,6,0,0,0),-1,13650),((4,4,2,0,0),-1,5005),((2,2,2,2,2),-1,462)]
    assert all(x["coefficient"]>0 for x in rows["odd"]["B5_virtual_expansion"])
    return {
        "schema":"11d-W65-fixed-raw-field-Lorentz-character-obstruction-v1",
        "input_sha256":{"W65_line":sha(w65)},
        "old_gauge_tail_even_odd":[56,32],
        "Weyl_denominator_terms":len(weyl),"B5_controls":controls,"by_parity":rows,
        "negative_even_terms":neg,"total_dimension_of_negative_even_terms":sum(x[2] for x in neg),
        "scope":"fixed raw W65: finite complexified Lorentz field representation already fails in even parity",
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("W65","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.W65)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["negative_even_terms"],z["total_dimension_of_negative_even_terms"],flush=True)
