#!/usr/bin/env python3
"""Bind the universal jet test and independently check the 44 Einstein controls."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


DUAL = "physical-dual-typed-first-local-gauge-20261119/"
INPUTS = {
    "upper": ("physical-fk-frozen-arbitrary-base-direct-bound-20261120/exact.json",
              "a9d8bb0175a5481326a69a8efc82fd9739788e39cbdb8a88f2a845bd614d50d8"),
    "weights": (DUAL + "frozen-null-generator-line-lifts-20261119.json",
                "53d918ea15faa8ac95dee294e30dad8b976e4b3a76a4d49d9d989b596e58e385"),
    "top": (DUAL + "frozen-null-top-volume-readout-20261119/sealed.json",
            "3944894e78e0fb647bc3ba8ce638205cb8d6a40068da39a53cf3735881fbd35b"),
    "ordinary": (DUAL + "frozen-null-ordinary-generators-20261119/sealed.json",
                 "16c4ee6f5940e4c836be042f1e6863fb69df0749994683e1ca567abc9402ca27"),
}


def tracefree_basis():
    off = [{(i,j):1,(j,i):1} for i,j in combinations(range(2,11),2)]
    diag = [{(i,i):1,(10,10):-1} for i in range(2,10)]
    return off+diag


def check_weyl():
    p = (1,1)+(0,)*9
    n = (1,-1)+(0,)*9
    g = (1,)+(-1,)*10
    p_up = tuple(x*y for x,y in zip(p,g,strict=True))
    assert sum(v*x for v,x in zip(p,n,strict=True))==0
    assert sum(x*y for x,y in zip(p,p_up,strict=True))==0
    assert sum(x*x*y for x,y in zip(n,g,strict=True))==0
    assert sum(x*y for x,y in zip(n,p_up,strict=True))==2
    x = {(i,a,b):n[a]*(b==i)-n[b]*(a==i) for i in range(2,11) for a in range(11) for b in range(11)}
    q = list(combinations(range(11),2))
    checks = {"weyl_bianchi":0,"weyl_ricci":0,"double_contraction":0,"curvature_ricci":0}
    readouts = []
    for h in tracefree_basis():
        c = {(a,b,d,e):sum(v*x[i,a,b]*x[j,d,e] for (i,j),v in h.items()) for a,b in q for d,e in q}

        def C(a,b,d,e):
            if a==b or d==e:
                return 0
            return (-1)**((a>b)+(d>e))*c[(*sorted((a,b)),*sorted((d,e)))]

        assert all(v==c[d,e,a,b] for (a,b,d,e),v in c.items())
        for a,b,d,e in combinations(range(11),4):
            assert C(a,b,d,e)+C(a,d,e,b)+C(a,e,b,d)==0
            checks["weyl_bianchi"]+=1
        for b in range(11):
            for e in range(11):
                assert sum(g[a]*C(a,b,a,e) for a in range(11))==0
                checks["weyl_ricci"]+=1
        contracted = {(b,e):sum(p_up[a]*p_up[d]*C(a,b,d,e) for a in (0,1) for d in (0,1))
                      for b in range(11) for e in range(11)}
        assert all(v==4*h.get(k,0) for k,v in contracted.items())
        checks["double_contraction"]+=len(contracted)

        def R(a,b,d,e):
            return (p[a]*p[d]*contracted[b,e]-p[b]*p[d]*contracted[a,e]
                    -p[a]*p[e]*contracted[b,d]+p[b]*p[e]*contracted[a,d])

        for b in range(11):
            for e in range(11):
                assert sum(g[a]*R(a,b,a,e) for a in range(11))==0
                checks["curvature_ricci"]+=1
        readouts.append([R(0,b,0,e) for b,e in [*combinations(range(2,11),2),*((i,i) for i in range(2,10))]])
    assert len(readouts)==44 and all(row==[4*(i==j) for j in range(44)] for i,row in enumerate(readouts))
    return {**checks,"independent_einstein_top_readouts":44,"diagonal_normalization":4}


def certify(root):
    data = {}
    for key,(name,pin) in INPUTS.items():
        b = (root/name).read_bytes()
        assert sha256(b).hexdigest()==pin
        data[key] = json.loads(b)
    assert data["top"]["PBW_exterior_degree"]==32
    assert data["top"]["global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module"]
    assert data["ordinary"]["actual_ordinary_null_fibre_ranks"]["Einstein"]==44
    assert data["ordinary"]["minimum_possible_degrees_by_sector"]["Einstein"]==4
    s = data["weights"]["source_packets"]["Einstein"]["weight_of_Maxwell"]
    top_pbw = (30,31,32)  # even Maxwell with zero degree-32, odd Rarita, even metric
    powers = [(s+i-j)//2 for i,j in enumerate(top_pbw)]
    assert s==38 and all((s+i-j)%2==0 for i,j in enumerate(top_pbw)) and powers==[4,4,4]
    hi = data["upper"]["new_uniform_origin_exponent_at_most"]
    assert hi==20
    checks = check_weyl()
    return {"schema":"11d-frozen-arbitrary-base-universal-defect-test-v1",
            "inputs":{key:p[1] for key,p in INPUTS.items()},"einstein_packet_minimum_momentum_powers":powers,
            "null_line_jet_order":2,"nonzero_linear_multiple_classes_at_least":checks["independent_einstein_top_readouts"],
            "ordinary_curvature_checks":checks,"uniform_annihilator_exact_form":"(q)+m^d",
            "verified_exponent_interval":[2,hi],"finite_membership_tests_needed_at_most":(hi-2).bit_length(),
            "exact_exponent_computed":False,"independent_frozen_K_claim":False}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    result = certify(a.root)
    with a.output.open("x") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")
