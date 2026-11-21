#!/usr/bin/env python3
"""Check the pure typed-H lift of the exact physical null metric."""

import argparse
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_reduced_null_module import FIBRES, dot, mul, psi_embedding
from verify_descendant_prolongation_certificate import sha
from verify_descendant_reduced_null_physical import action, accum, build_metric_rows


def metric_source(data, cl, physical, seed):
    labels, coord = psi_embedding(data, physical)
    assert seed["psi_coordinate_labels"] == [list(x) for x in labels]
    psi = [{} for _ in range(FIBRES)]
    for m,k,a,b,c,d in seed["exact_solutions"][0]["psi_seeds"]:
        psi[m][k] = (Q(a,b),Q(c,d))
    v = [{k:z for k,row in enumerate(coord) if any(z:=dot(row,pm))} for pm in psi]
    source = []
    for row in v:
        dst = {}
        for k,z in row.items():
            a,s = divmod(k,32)
            j,w = cl["gamma_columns"][0][s]
            # Normalize the input H in the Fock model d. For the physical
            # raw D=sqrt(i)d, this H must additionally be divided by sqrt(i).
            accum(dst,32*a+j,mul((0,Q(-1,2)),z),w)
        source.append(dst)
    return psi, coord, source


def metric_output(cl, source, fixture):
    terms = [[[] for _ in range(320)] for _ in range(16)]
    for k,out in enumerate(fixture["typed_H_columns"]):
        for d,i,(a,b,c,e) in out:
            if d<16:
                terms[d][k].append((i,(Q(a,b),Q(c,e))))
    out=[]
    for m in range(FIBRES):
        actual = {}
        trace = {}
        for k,z in source[m].items():
            a,s = divmod(k,32)
            t,c = cl["gamma_columns"][a+1][s]
            accum(trace,t,z,c)
        assert not trace
        for d in range(16):
            for k,z in action(d,m,source).items():
                for i,c in terms[d][k]:
                    accum(actual,i,mul(z,c))
        out.append(actual)
    return out


def check(data, cl, physical, seed, fixture):
    psi, coord, source = metric_source(data, cl, physical, seed)
    pairs = list(combinations_with_replacement(range(2,11),2))
    out_labels = [tuple(p) for p in fixture["h_component_labels"]]
    h_rows = build_metric_rows(cl,coord,pairs)
    expected = [{out_labels.index(pairs[i]):z for i,row in enumerate(h_rows[0])
                 if any(z:=dot(row,psi[m^1]))} for m in range(FIBRES)]
    assert metric_output(cl,source,fixture)==expected
    return {
        "metric_equations_verified_over_Qi":FIBRES*len(out_labels),
        "gamma_trace_fibres_verified":FIBRES,
        "source":"H=-i Gamma^0 v/(2 sqrt(i)); Psi=0",
        "scope":"Literal metric output at the reference null momentum. The induced A3 and gravitino output of this H are not included.",
    }


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("descendant","clifford","physical","seed","metric","output"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    files=[a.descendant,a.clifford,a.physical,a.seed,a.metric]
    data,cl,physical,seed,metric=(json.loads(f.read_bytes()) for f in files)
    assert seed["input_sha256"]=={p.name:sha(p) for p in files[:3]}
    out=check(data,cl,physical,seed,metric)
    out.update(schema="11d-typed-metric-reduced-null-physical-lift-v1",
               input_sha256={p.name:sha(p) for p in files})
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
