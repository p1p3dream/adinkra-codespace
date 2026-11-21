#!/usr/bin/env python3
"""Replay spinor boost weights and inventory the finite universal lift packets."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from seal_selected_vertex_torsion_Betti import weyl_dimension
from verify_primitive_curvature_local_resolution import slash
from verify_selected_equation_q_factorization import scale
from solve_descendant_prolongations import axpy


INPUTS = {
    "dual_split": ("physical-fk-frozen-universal-dual-split-20261120/exact.json",
                   "564138ecf4fd7cb17a4abbc4d8831642f3d1b40e4ab63ccad7842a8edbda8920"),
    "weights": ("physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json",
                "53d918ea15faa8ac95dee294e30dad8b976e4b3a76a4d49d9d989b596e58e385"),
    "clifford": ("physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
                 "869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928"),
}
DOUBLED = {"Maxwell":(2,2,2,2,0),"Rarita":(3,3,1,1,1),"Einstein":(4,4,0,0,0)}
OFFSETS = {"Maxwell":0,"Rarita":1,"Einstein":2}


def boost(gamma):
    p = (1,1)+(0,)*9
    n = (Fraction(-1,2),Fraction(1,2))+(0,)*9
    P = lambda c:slash(gamma,p,c)
    N = lambda c:slash(gamma,n,c)
    p_plus = lambda c:scale(P(N(c)),Fraction(1,2))
    p_minus = lambda c:scale(N(P(c)),Fraction(1,2))
    tr = 0
    for j in range(32):
        v={(0,j):1}
        a,b=p_plus(v),p_minus(v)
        tr+=a.get((0,j),0)
        total=dict(a)
        axpy(total,b,1)
        assert total==v and p_plus(a)==a and p_minus(b)==b and not p_plus(b) and not p_minus(a)
        assert not P(a) and P(b)==P(v) and p_plus(P(v))==P(v) and not P(P(v))
    assert tr==16
    return {"literal_columns":32,"plus_projector_rank":int(tr),
            "slash_p_raises_doubled_boost_weight_from":-1,"slash_p_raises_doubled_boost_weight_to":1}


def packet(sector, exponent, physical_increments):
    c=32-OFFSETS[sector]
    def dimensions(k, external):
        bands = []
        for i in range(33):
            if k<i or (k-i)%2:
                continue
            ell=(k-i)//2
            weight = (DOUBLED[sector][0]+2*ell,*DOUBLED[sector][1:])
            dim=weyl_dimension(weight)
            bands.append({"PBW_degree":i,"coefficient_degree":ell,"coefficient_dimension":dim,
                          "unrestricted_dimensions":external*comb(32,i)*dim})
        return {"effective_weight":k,"bands":bands,"unrestricted_dimensions":sum(x["unrestricted_dimensions"] for x in bands)}

    out={}
    for kind, external in (("H",320),("scale",1)):
        inc=physical_increments[kind]
        assert inc["Rarita"]-1==inc["Maxwell"]
        out[kind]={"matter":dimensions(c+2*exponent-inc["Maxwell"],external),
                   "metric":dimensions(c+2*exponent-inc["Einstein"]+2,external)}
    return {"sector":sector,"multiplier_momentum_degree":exponent,"packets":out}


def certify(root):
    data={}
    for k,(path,pin) in INPUTS.items():
        b=(root/path).read_bytes()
        assert sha256(b).hexdigest()==pin
        data[k]=json.loads(b)
    assert data["dual_split"]["uniform_frozen_defect_exponent_interval"]==[2,4]
    d={"Maxwell":2,"Rarita":3,"Einstein":4}
    assert d==data["dual_split"]["ordinary_free_factorization_exponent_bounds"]
    assert [weyl_dimension(w) for w in DOUBLED.values()]==[330,1408,1144]
    layout=[packet(s,j,data["weights"]["literal_curvature_weight_increments"])
            for s,j in (("Rarita",2),("Einstein",2),("Einstein",3))]
    expected=[(30,31,32,33),(29,30,31,32),(31,32,33,34)]
    for z, weights in zip(layout,expected,strict=True):
        p=z["packets"]
        assert tuple(p[h][x]["effective_weight"] for x in ("matter","metric") for h in ("H","scale"))==weights
    return {"schema":"11d-frozen-graded-universal-membership-packets-v1","input_sha256":{k:v[1] for k,v in INPUTS.items()},
            "literal_spinor_boost":boost(data["clifford"]["gamma_columns"]),
            "ordinary_dual_twists_and_exact_free_factorization_exponents":d,
            "minimum_ordinary_dual_momentum_degrees":{k:0 for k in d},
            "remaining_actual_membership_packets":layout,
            "known_free_lift_control_packets":[packet(s,j,data["weights"]["literal_curvature_weight_increments"])
                                               for s,j in (("Rarita",3),("Einstein",4))],
            "remaining_actual_membership_tests_computed":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=certify(a.root)
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
