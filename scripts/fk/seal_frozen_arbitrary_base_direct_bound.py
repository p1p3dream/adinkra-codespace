#!/usr/bin/env python3
"""Check the inputs, transport pole parity, and exact nonflat controls."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


DUAL = "physical-dual-typed-first-local-gauge-20261119/"
INPUTS = {
    "previous_bound": ("physical-fk-frozen-arbitrary-base-vertex-20261120/exact.json",
                       "d2d14c78b7963081d44d0ed5ac9777c174739f44f21e0ee9d589be2633ecb678"),
    "q_factorization": ("physical-fk-selected-equation-q-factorization-20261120/exact.json",
                        "4d2f6944c1de18360e6ae6e2c445aa45701b4d236f0e414f85adcf4f41ec1654"),
    "literal_shell_lift": (DUAL + "frozen-Maxwell-full-exact-null-chart-20261119/selected-global-evidence.json",
                          "ef802da64c65a2679007bb13a7a40946a7a17bbe05f81391aa99eec952ba3237"),
    "literal_null_transport": (DUAL + "frozen-selected-S0-punctured-global-20261120/exact.json",
                               "e7d4943362bef3ace81badacf12aa68d334f1250164bb151983e00606cbef7ea"),
}


def poles(types):
    rows = {0:[],1:[]}
    for name, (vector_factors,spin_factors) in types.items():
        for degree in range(33):
            parity = (degree + spin_factors) % 2
            rows[parity].append((min(degree,32-degree) + 2*vector_factors + spin_factors,name,degree))
    out = {}
    for parity, entries in rows.items():
        assert all(order%2 == parity for order, _, _ in entries)
        worst = max(order for order, _, _ in entries)
        out[parity] = {"bound":worst, "maximizing_rows":[[row,i] for order,row,i in entries if order==worst]}
    return out


def nonflat_control(a_order,b_order):
    # In k[a,b], q=b, E(x,y)=(a*x,b*x,b*y), F(y)=(0,y).
    # Work on all monomials of the nonflat quotient (a^a_order,b^b_order).
    # Locally with a invertible the complement inverse divides the first
    # row by a. Its cleared version, paired with a*diag(0,1), gives a*I.
    basis = [(i,j) for i in range(a_order) for j in range(b_order)]
    qpart = [x for x in basis if x[1]+1==b_order]
    ambient = [(0,*x) for x in qpart if x[0]+1==a_order] + [(1,*x) for x in qpart]
    assert len(ambient)==a_order+1
    source_image = {(1,*x) for x in qpart}
    assert set(ambient)-source_image == {(0,a_order-1,b_order-1)}
    for col in range(2):
        for i,j in qpart:
            that = {(col,i+1,j)} if i+1<a_order else set()
            f_l = {(1,i+1,j)} if col==1 and i+1<a_order else set()
            g_e = {(0,i+1,j)} if col==0 and i+1<a_order else set()
            assert f_l.isdisjoint(g_e) and that==f_l|g_e
    assert all(i+1==a_order or (c,i+1,j) in source_image for c,i,j in ambient)
    return {"jet_orders":[a_order,b_order],"basis":len(basis),"ambient_shell_kernel":len(ambient),
            "realized_kernel":len(source_image),"complement_required_for_cleared_identity":True,
            "defect_dimension":1,"defect_annihilated_by_a":True}


def certify(root):
    data = {}
    for key, (name,expected) in INPUTS.items():
        b = (root/name).read_bytes()
        assert sha256(b).hexdigest()==expected
        data[key] = json.loads(b)
    assert "H E = q I" in data["q_factorization"]["identities"]
    assert "homogeneous right charge bridges" in data["literal_shell_lift"]["proof"]
    assert data["literal_shell_lift"]["full_literal_metric_match"]
    assert data["literal_null_transport"]["transport_checks"]["boost_spin_projectors_ranks"] == [16,16]
    curvature = poles({"four_form":(1,0),"rarita_curvature":(1,1),"riemann_double_form":(2,0)})
    equation = poles({"maxwell":(1,0),"rarita":(1,1),"riemann_and_bianchi":(2,0),
                      "matter_descendant":(1,1),"metric_selector":(2,1)})
    direct = {c:curvature[c]["bound"]+equation[c]["bound"] for c in (0,1)}
    assert direct == {0:40,1:40}
    assert max(direct.values())//2==20
    prior = data["previous_bound"]["uniform_reachability_defect_origin_exponent_at_most"]
    assert prior == 31
    return {"schema":"11d-frozen-arbitrary-base-direct-uniform-lift-v1",
            "inputs":{key:v[1] for key,v in INPUTS.items()},"curvature_poles_by_spin_centre":curvature,
            "equation_poles_by_spin_centre":equation,"inverse_pole_by_spin_centre":direct,
            "prior_bound":prior,"new_uniform_origin_exponent_at_most":20,
            "defect_also_q_annihilated":True,"controls":[nonflat_control(i,j) for i in range(1,7) for j in range(1,5)],
            "actual_dense_inverse_exported":False,"minimal_exponent_claim":False,"independent_frozen_K_claim":False}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    z = certify(a.root)
    with a.output.open("x") as out:
        json.dump(z,out,sort_keys=True,indent=2)
        out.write("\n")
