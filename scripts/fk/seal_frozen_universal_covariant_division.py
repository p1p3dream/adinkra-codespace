#!/usr/bin/env python3
"""Compare covariant packets for injective multiplication by a highest null form."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


PIN = "b1b53c1ab950d27310e4d30335738068e1d607cfd3db504abbfdd4fbc73033bf"


def certify(path):
    blob=path.read_bytes()
    assert sha256(blob).hexdigest()==PIN
    report=json.loads(blob)
    assert report["direct_character_cross_checks"]==90
    cases={(r["sector"],r["multiplier_momentum_degree"]):r["packets"] for r in report["cases"]}
    steps={}
    for s,j in (("Rarita",2),("Einstein",2),("Einstein",3)):
        lo,hi=(cases[s,k] for k in (j,j+1))
        label=f"{s}:{j}->{j+1}"
        steps[label]={}
        for kind in ("H","scale"):
            for sector in ("matter","metric"):
                before={x["PBW_degree"]:x for x in lo[kind][sector]["bands"]}
                after={x["PBW_degree"]:x for x in hi[kind][sector]["bands"]}
                assert before.keys()<=after.keys()
                assert all(after[r]["coefficient_degree"]==z["coefficient_degree"]+1 for r,z in before.items())
                delta={r:z["covariant_inputs"]-before.get(r,{}).get("covariant_inputs",0) for r,z in after.items()}
                assert all(n>=0 for n in delta.values())
                step={"from":lo[kind][sector]["covariant_inputs"],"to":hi[kind][sector]["covariant_inputs"],
                      "new_columns":sum(delta.values()),"new_columns_by_PBW_degree":{r:n for r,n in delta.items() if n}}
                assert step["to"]-step["from"]==step["new_columns"]
                steps[label][f"{kind}_{sector}"]=step
    zero_steps={s:all(not r["new_columns"] for r in z.values()) for s,z in steps.items()}
    assert zero_steps=={"Rarita:2->3":False,"Einstein:2->3":False,"Einstein:3->4":True}
    for name,step in steps.items():
        assert all(not step[k]["new_columns"] for k in ("H_metric","scale_metric","scale_matter"))
    assert [steps[k]["H_matter"]["new_columns"] for k in steps]==[89,42,0]
    return {"schema":"11d-frozen-universal-covariant-division-v1","covariant_count_sha256":PIN,
            "multiplication_by_null_highest_form":steps,"no_growth":zero_steps,
            "new_uniform_exponent_interval":[2,3],"Einstein_cubic_membership_proved":True,
            "quadratic_Einstein_and_Rarita_metric_packets_proved":True,
            "quadratic_nonflat_matter_packets_left":["Rarita","Einstein"],"exact_exponent_decided":False,
            "independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("inventory",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=certify(a.inventory)
    with a.output.open("x") as out:
        json.dump(z,out,sort_keys=True,indent=2)
        out.write("\n")
