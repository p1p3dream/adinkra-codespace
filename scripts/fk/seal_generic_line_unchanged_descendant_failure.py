#!/usr/bin/env python3
"""Show the sole ordinary descent line is not an unchanged off-shell F."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
from math import prod

from replay_ordinary_null_weyl_dependencies import P,sha


def obj(p):
    return json.loads(p.read_text())


def main():
    a=ArgumentParser(description=__doc__)
    for name in ("generic","scale","literal","timelike","fixture","certificate","out"):
        a.add_argument(name,type=Path)
    p=a.parse_args()
    g=obj(p.generic)
    assert (g["rank_characteristic_zero"],g["kernel_dimension"])==(76,1)
    assert g["basis"]==[[[1,8,0],[2,-4,0],[15,-1,0],[16,1,0],[17,1,0],[18,-1,0]]]
    d=obj(p.timelike)
    assert d["fixture_sha256"]==sha(p.fixture) and d["certificate_sha256"]==sha(p.certificate)
    assert d["psi_image_dimension"]==0 and d["second_rows"]==168960
    q=obj(p.scale/"sealed.json")
    assert q["ordinary_Riemann_zero_on_null"] and not q["independent_scale_needed_on_null"]
    diag=p.scale/"metric.jsonl"
    k=q["plans"]["metric"]
    assert k["rows_sha256"]==sha(diag) and k["route_sha256"]==sha(p.scale/"metric.txt")
    assert int(k["absolute_integer_bound"])<int(k["prime_product"])==prod(P[:3])
    samples=[json.loads(s) for s in diag.read_text().splitlines()]
    assert [c["prime"] for c in samples]==P[:3]
    assert all(not c["errors"] and c["witness"]==[0,0,0] and not any(c["G4_degrees_15_13_11"]) for c in samples)
    r=obj(p.literal/"sealed.json")
    assert r["frame_only_with_zero_scale"] and r["strict_full_null_Rarita_operator_nonzero"]
    first=r["probes"][0]
    number,key=first["witness"]
    x=Fraction(number)
    assert x==Fraction(2816,3) and not first["literal_zero"]
    assert first["route_sha256"]==sha(p.literal/"probe-0.txt")
    raw=p.literal/"resized/r0.jsonl"
    f=[json.loads(s) for s in raw.read_text().splitlines()]
    assert [c["prime"] for c in f]==P[:3]
    for field,c in zip(P,f):
        assert not c["errors"] and c["routes"]==43841
        assert c["witness"]==[key,x.numerator*pow(x.denominator,-1,field)%field,0]
    result={"schema":"11d-generic-ordinary-descent-line-not-unchanged-offshell-F-v1",
            "generic_kernel":g["basis"],"null_Rarita_literal_witness":{"coefficient":str(x),"key":key},
            "null_conformal_completion":0,
            "unchanged_descendant_forces_polynomial_Rarita_zero":True,
            "line_cannot_supply_unchanged_offshell_F_with_the_unique_gradient_metric_completion":True,
            "physical_Euler_image":g["null_physical_curvature_image"],
            "inputs":{"generic_joint":sha(p.generic),"null_scale":sha(p.scale/"sealed.json"),
                      "literal_null_Rarita":sha(p.literal/"sealed.json"),"literal_null_Rarita_fields":sha(raw),
                      "timelike_prolongation":sha(p.timelike)},
            "scope":"The canonical polynomial conformal completion of the corrected line fails the unchanged full-superfield descendant. It can still satisfy scalar-gauge descent, and a changed descendant is not excluded."}
    with p.out.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print("The unique gauge-descending line fails the unchanged off-shell descendant: literal Rarita coefficient 2816/3.")


if __name__=="__main__":
    main()
