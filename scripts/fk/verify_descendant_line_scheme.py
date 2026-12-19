#!/usr/bin/env python3
"""Verify sharp origin exponents on the timelike and null momentum lines."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import add, echelon, shifts
from verify_descendant_origin_first_order import verify_maxwell
from verify_descendant_prolongation_certificate import (
    check_first, compare_euler, globalize, second_projected, sha,
)
from verify_primitive_curvature_local_resolution import clifford, wedge


def inputs(data, null):
    return [data / (("prolongation-null-fixture.json" if null else "prolongation-fixture.json")),
            data / (("null-rational-maps-and-minors.json" if null
                     else "timelike-rational-maps-and-minors.json"))]


def check_comparison(data, null):
    fixture_path, cert_path = inputs(data, null)
    fixture_raw = fixture_path.read_bytes()
    f, c = json.loads(fixture_raw), json.loads(cert_path.read_bytes())
    assert sha(fixture_path) == c["fixture_sha256"]
    first, t = check_first(f,c["first"])
    assert t["allowed_A3_dimension"] == 120
    assert c["second_sectors"] == list(range(32))
    assert all(b["rank_auxiliary"] == b["auxiliary_columns"] for b in c["second"])
    second, nr = second_projected(f,first,c["second"])
    dims = [len(echelon(m)) for m in second]
    assert sum(dims) == (128 if null else 0)
    return f,c,second,{
        "fixture_sha256":sha(fixture_path), "certificate_sha256":sha(cert_path),
        "first":t, "second_rows":nr, "second_projected_psi_dimension":sum(dims),
        "second_auxiliary_ranks_complete":True,
        "line_annihilators": ({"t_times_Rarita_Euler":True,"t_times_Maxwell_Euler":True}
                              if null else {"t_R":True,"t_squared_G4":True}),
    }


def maxwell_rows(null_fixture, null_second, euler):
    vectors, _, _, bx = shifts(null_fixture)
    physical = []
    for tau, block in enumerate(null_second):
        rows = [32*mu+(tau^bx^h) for mu,h in enumerate(vectors)]
        physical.extend(globalize(rows,block))
    assert len(physical)==128
    check=compare_euler(euler["psi"],physical)
    assert check["rank"]==192
    axis = (1, 1) + (0,) * 9
    checks = 0
    for v in physical:
        for d in range(32):
            A = {}
            for i, mask in enumerate(null_fixture["forms"]):
                value = sum(x*v.get(k,0) for k,x in null_fixture["w2"][i][d])
                add(A,(mask,0),value)
            G = wedge(axis,A)
            assert not wedge(axis,G,True)
            checks += 1
    assert checks == 4096
    return {"direct_maxwell_checks_on_descendant_of_physical_Rarita":checks,
            "physical_Rarita_basis_columns":len(physical)}


def null_origin_rarita_sharp(gamma):
    axis=(1,1)+(0,)*9
    W=lambda z:clifford(gamma,z,True)
    T=lambda z:clifford(gamma,z,False)
    span={}
    for a in range(1,11):
        for s in range(32):
            psi={(1<<a,s):1}
            R=wedge(axis,psi)
            # W T^2 -2T equals the ordinary triple-gamma Euler contraction
            # up to a nonzero common scalar.
            E=W(T(T(R)))
            for k,c in T(R).items():
                add(E,k,-2*c)
            # W^2 on the actual R and the chart-projected right side agree
            # after restoring the e0+e1 wedge. This checks the theta-linear
            # A potential used modulo t^2 on all 320 ordinary psi columns.
            e = W(W(R))
            A={}
            for (rm,d),x in e.items():
                if rm&1:
                    add(A,(rm^1,d),x)
            assert wedge(axis,A)==e
            if E:
                span[a,s] = len(E)
    assert span
    return {"t_mod_t_squared_nonzero_Rarita_Euler":len(span),
            "theta_linear_descendant_checked_columns":320}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    data=a.directory
    _,_,_,timelike=check_comparison(data,False)
    f,c,psi,null=check_comparison(data,True)
    global_path=data/"global-translation-20261119.json"
    gamma=json.loads(global_path.read_bytes())["gamma_columns"]
    euler_path=data/"null-euler-fixture.json"
    euler=json.loads(euler_path.read_bytes())
    null.update(maxwell_rows(f,psi,euler))
    null.update(null_origin_rarita_sharp(gamma))
    null["euler_fixture_sha256"]=sha(euler_path)
    first_path,_=inputs(data,True)
    null.update(verify_maxwell(first_path.read_bytes(),c,axis1=1))
    jet_path=data/"origin-off-euler-jets-20261119.json"
    jet=json.loads(jet_path.read_bytes())
    assert jet["rarita_euler_counterexamples"]==320
    assert jet["Maxwell_origin_jets"]["nonzero_Maxwell_residual_columns"]==120
    timelike["sharp_origin_jet_sha256"]=sha(jet_path)
    output={"schema":"11d-unchanged-descendant-line-scheme-v1",
            "global_gamma_fixture_sha256":sha(global_path),
            "nonnull":timelike,"null":null,
            "scope":"Gamma brackets specialized symbolically to p=t n; arbitrary modules over Q(i)[t] with ordinary curls. No inference on the multivariate origin intersection."}
    a.output.write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output))


if __name__=="__main__":
    main()
