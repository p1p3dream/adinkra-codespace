#!/usr/bin/env python3
"""Exact B4 character and signed-swap preflight for the next j6-scalar gate."""

from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_theta11_j6_theta12_k7_character_independent_v1 as prior

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def exterior_characters(max_degree):
    spin = list(itertools.product((-1,1),repeat=4))
    result = [{(0,0,0,0):1}] + [{} for _ in range(max_degree)]
    for weight in spin:
        for degree in range(max_degree,0,-1):
            for old,count in list(result[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                result[degree][new]=result[degree].get(new,0)+count
    return result


def main():
    prepath=BASE/"theta12_lift_preflight.json"
    pre=json.loads(prepath.read_text())
    assert pre["passed"]
    characters=exterior_characters(9)
    rho,weyl=prior.weyl_orbit()
    target={"16":(1,1,1,1),"128":(3,1,1,1)}
    source={"36":(2,2,0,0),"84":(2,2,2,0),"126":(2,2,2,2)}
    sectors={}
    for name,degrees,types in (("theta11_j8",(8,3),target),
                               ("theta12_k9",(9,3),source)):
        sectors[name]={}
        for label,highest in types.items():
            sectors[name][label]={
                "highest_multiplicity":prior.multiplicity(
                    characters,degrees,highest,rho,weyl),
                "weight_columns":prior.coefficient(characters,degrees,highest)}
    assert {key:value["highest_multiplicity"] for key,value in sectors["theta11_j8"].items()} == {"16":12,"128":34}
    assert {key:value["highest_multiplicity"] for key,value in sectors["theta12_k9"].items()} == {"36":15,"84":20,"126":23}
    assert all(value["highest_multiplicity"] == pre["theta11_target_by_radical_degree"][8][key]
               for key,value in sectors["theta11_j8"].items())
    assert all(value["highest_multiplicity"] == pre["theta12_source_by_radical_degree"][9][key]
               for key,value in sectors["theta12_k9"].items())
    target_files=[BASE/f"theta11_target_highest_fast_j3_{typ}.json"
                  for typ in ("16","128")]
    source_files=[BASE/f"theta12_source_highest_fast_k3_{typ}.json"
                  for typ in ("36","84","126")]
    paths=[prepath,*target_files,*source_files]
    report={
        "schema":"direct-splitting-fourform330-theta11-j8-theta12-k9-preflight-v1",
        "passed":True,
        "sectors":sectors,
        "theta11_j8_physical_target_channels":4*12+2*34,
        "theta12_k9_physical_correction_channels":15+2*20+23,
        "signed_factor_swap":{"j3_to_j8":1,"k3_to_k9":-1},
        "existing_exact_basis_files":[str(path.relative_to(ROOT))
                                      for path in target_files+source_files],
        "bindings":{str(path.relative_to(ROOT)):digest(path) for path in paths},
        "boundary":"Character and signed exterior-factor-swap preflight only. No full swapped-basis raising audit, physical target pairing, correction image, joint lift rank or scalar survival claim.",
    }
    output=BASE/"theta11_j8_theta12_k9_preflight_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "target":report["theta11_j8_physical_target_channels"],
                      "correction":report["theta12_k9_physical_correction_channels"]}))


if __name__=="__main__":main()
