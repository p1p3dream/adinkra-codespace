#!/usr/bin/env python3
"""Bind the dual equation split and replay the three homogeneous multipliers."""

from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford, slash, wedge
from verify_selected_equation_q_factorization import ETA, cross_trace, exterior_slot, masks, scale

DUAL = "physical-dual-typed-first-local-gauge-20261119/"
INPUTS = {
    "right_presentation": (DUAL + "frozen-selected-shell-right-presentation-20261119/sealed.json",
                           "5b92c177a54efc913cffac8f9ad2020266f2ebd40248992b9f560453f2ee8aee"),
    "ordinary_generators": (DUAL + "frozen-null-ordinary-generators-20261119/sealed.json",
                             "16c4ee6f5940e4c836be042f1e6863fb69df0749994683e1ca567abc9402ca27"),
    "vertex": ("physical-fk-selected-vertex-torsion-Betti-20261120/exact.json",
               "602dbb943ee04198ff9b5859d0c93fafe887a255f3fe5395dbfa61878455dde8"),
    "q_identity": ("physical-fk-selected-equation-q-factorization-20261120/exact.json",
                   "4d2f6944c1de18360e6ae6e2c445aa45701b4d236f0e414f85adcf4f41ec1654"),
    "lower": ("physical-fk-frozen-arbitrary-base-universal-test-20261120/exact.json",
              "4a7eb2451878f2b39477411f68de184f20ba70e4abeb4064771b5e86ce8d3d51"),
    "clifford": ("physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
                 "869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928"),
}


def top_pairing_control():
    n = 5
    top = tuple(range(n))

    @lru_cache(None)
    def coefficient(word):
        for k,(x,y) in enumerate(zip(word,word[1:])):
            if x==y:
                return (x+2)*coefficient(word[:k]+word[k+2:])
            if x>y:
                swapped = word[:k]+(y,x)+word[k+2:]
                reduced = word[:k]+word[k+2:]
                return -coefficient(swapped)+(1+x+y)*coefficient(reduced)
        return int(word==top)

    words = sorted([q for i in range(n+1) for q in combinations(top,i)],key=lambda q:(len(q),q))
    cols = [tuple(x for x in top if x not in row) for row in words]
    a = [[coefficient(x+y) for y in cols] for x in words]
    assert all(not a[i][j] for i in range(len(words)) for j in range(i+1,len(words)))
    assert all(abs(a[i][i])==1 for i in range(len(words)))
    assert any(a[i][j] for i in range(len(words)) for j in range(i))
    return len(words)**2


def check_sections(gamma):
    p = (1,1)+(0,)*9
    us = [(1,0)+(0,)*9,(1,-1)+(0,)*9,(2,1,3)+(0,)*8,(1,1,2)+(0,)*8]
    dot = lambda x,y:sum(g*a*b for g,a,b in zip(ETA,x,y,strict=True))
    check = {"Maxwell":0,"Rarita":0,"Einstein":0}
    nnz = {k:0 for k in check}
    assert dot(p,p)==0
    T = lambda x:clifford(gamma,x,False)
    W = lambda x:clifford(gamma,x,True)
    P = lambda x:slash(gamma,p,x)
    e = lambda x:wedge(p,x)
    I = lambda x:wedge(p,x,True)

    def rarita18(C):
        x = I(C)
        y = scale(x,9)
        axpy(y,W(T(x)),-1)
        return e(P(y))

    # Normalized transverse Weyl curvature basis (36 off-diagonal and 8 tracefree diagonal).
    hset = [{(1<<i,1<<j):1,(1<<j,1<<i):1} for i,j in combinations(range(2,11),2)]
    hset += [{(1<<i,1<<i):1,(1<<10,1<<10):-1} for i in range(2,10)]
    for u in us:
        a = dot(p,u)
        eu = lambda x:wedge(u,x)
        iu = lambda x:wedge(u,x,True)
        for m in masks(4):
            z = e(I({(m,0):1}))
            assert not e(z) and not I(z)
            assert e(I(eu(iu(z))))==scale(z,a*a)
            check["Maxwell"]+=1
            nnz["Maxwell"]+=bool(z)
        for m in masks(2):
            for spin in range(32):
                z = rarita18({(m,spin):1})
                assert not e(z) and not T(z) and not I(z) and not P(z)
                x = iu(z)
                y = slash(gamma,u,x)
                C = eu(y)
                assert I(C)==scale(y,a) and not T(y)
                assert rarita18(C)==scale(z,18*a**3)
                check["Rarita"]+=1
                nnz["Rarita"]+=bool(z)
        for h in hset:
            z = exterior_slot(p,exterior_slot(p,h,0),1)
            assert z and not cross_trace(z)
            x = exterior_slot(u,exterior_slot(u,z,0,True),1,True)
            assert not cross_trace(x)
            C = exterior_slot(u,exterior_slot(u,x,0),1)
            p2 = exterior_slot(p,exterior_slot(p,C,0,True),1,True)
            assert p2==scale(x,a*a) and not cross_trace(p2)
            assert exterior_slot(p,exterior_slot(p,p2,0),1)==scale(z,a**4)
            check["Einstein"]+=1
            nnz["Einstein"]+=bool(z)
    assert all(nnz.values())
    return {"literal_checks":check,"nonzero_source_columns":nnz,"linear_momentum_values":[dot(p,u) for u in us]}


def certify(root):
    data={}
    for key,(name,pin) in INPUTS.items():
        b=(root/name).read_bytes()
        assert sha256(b).hexdigest()==pin
        data[key]=json.loads(b)
    right=data["right_presentation"]
    assert right["generator_degree_zero_dimension"]==330 and right["minimal_degree_one_relations"]==9152
    assert right["degree_four_no_q_rank"]==1750
    assert "H E = q I" in data["q_identity"]["identities"]
    fibres=data["ordinary_generators"]["actual_ordinary_null_fibre_ranks"]
    ordinary=sum(fibres.values())
    assert ordinary==256
    central=data["vertex"]["full_central_polynomial_ring"]
    rpbw=data["vertex"]["full_right_PBW_algebra"]
    Wdim=central["central_sections"]["Einstein"]["generators"]
    assert Wdim==1144 and 330+Wdim==rpbw["ambient_cokernel_beta_1"]
    minimal=central["selected_torsion_beta_0_1"][0]
    assert minimal==2882 and minimal+Wdim==central["ambient_cokernel_beta_1"]
    assert data["lower"]["verified_exponent_interval"]==[2,20]
    return {"schema":"11d-frozen-universal-dual-equation-split-v1","input_sha256":{k:v[1] for k,v in INPUTS.items()},
            "reflexive_summand_generic_rank":ordinary,"reflexive_summand_central_generators":minimal,
            "split_vertex_weyl_summand_dimension":Wdim,"left_PBW_generators":330+Wdim,
            "ordinary_free_factorization_exponent_bounds":{"Maxwell":2,"Rarita":3,"Einstein":4},
            "uniform_frozen_defect_exponent_interval":[2,4],"remaining_membership_tests_at_most":2,
            "top_pairing_nonorthogonal_exact_controls":top_pairing_control(),
            "section_controls":check_sections(data["clifford"]["gamma_columns"]),
            "exact_annihilator_exponent_decided":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    result=certify(a.root)
    with a.output.open("x") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")
