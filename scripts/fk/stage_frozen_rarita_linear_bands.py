#!/usr/bin/env python3
"""Compile the literal linear Rarita or Einstein matter source bands."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from stage_frozen_opposite_pair_highest import stage
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def main(fixture, inventory, out, carrier, grades, stage_only, sector):
    F,I=fixture.read_bytes(),inventory.read_bytes()
    assert sha256(F).hexdigest()==GAMMA_PIN
    z=json.loads(I)
    assert z["schema"]=="11d-frozen-universal-linear-sector-inventory-v1"
    z,= [x for x in z["cases"] if (x["sector"],x["multiplier_momentum_degree"])==(sector,1)]
    p=z["packets"][carrier]["matter"]["bands"]
    bands=[dict(PBW_degree=x["PBW_degree"],
                exact_polynomial_covariant_dimension=x["covariant_inputs"],
                Spin9_intertwiners_before_polynomial_extension=x["complementary_pair_Spin9_intertwining_dimension"])
           for x in p if x["covariant_inputs"] and x["PBW_degree"] in grades]
    assert len(bands)==len(grades)
    manifest=stage(json.loads(F),bands,out,sector,1,carrier,grades,
                   tuple(range(3,11)),stage_only=stage_only)
    assert stage_only or all(f["exact_rank_from_characteristic_zero_ceiling"]
                             for b in manifest["bands"].values() for f in b["fields"].values())
    manifest.update(fixture_sha256=GAMMA_PIN,linear_inventory_sha256=sha256(I).hexdigest())
    (out/"manifest.json").write_text(json.dumps(manifest,separators=(",",":"))+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("fixture","inventory","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--carrier",default="H",choices=("H","scale"))
    p.add_argument("--sector",default="Rarita",choices=("Einstein","Rarita"))
    p.add_argument("--grades",type=int,nargs="+",required=True)
    p.add_argument("--stage-only",action="store_true")
    a=p.parse_args()
    main(a.fixture,a.inventory,a.out,a.carrier,a.grades,a.stage_only,a.sector)
