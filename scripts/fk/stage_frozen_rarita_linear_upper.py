#!/usr/bin/env python3
"""Compile the complete uppermost linear Rarita matter source in two fields."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from stage_frozen_opposite_pair_highest import stage
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def main(fixture, counts, target, carrier):
    F,C=fixture.read_bytes(),counts.read_bytes()
    assert sha256(F).hexdigest()==GAMMA_PIN
    J=json.loads(C)
    assert J["schema"]=="11d-frozen-universal-linear-sector-inventory-v1"
    a=next(z for z in J["cases"] if z["sector"]=="Rarita" and z["multiplier_momentum_degree"]==1)
    packet=a["packets"][carrier]["matter"]["bands"]
    supported=[z for z in packet if z["covariant_inputs"]]
    r=28 if carrier=="H" else 29
    assert max(z["PBW_degree"] for z in supported)==r
    b=next(z for z in supported if z["PBW_degree"]==r)
    assert b["coefficient_degree"]==0
    row=dict(PBW_degree=r,exact_polynomial_covariant_dimension=b["covariant_inputs"],
             Spin9_intertwiners_before_polynomial_extension=b["complementary_pair_Spin9_intertwining_dimension"])
    out=stage(json.loads(F),[row],target,"Rarita",1,carrier,[r],tuple(range(3,11)))
    assert all(e["exact_rank_from_characteristic_zero_ceiling"] for e in out["bands"][str(r)]["fields"].values())
    out.update(fixture_sha256=GAMMA_PIN,linear_inventory_sha256=sha256(C).hexdigest())
    (target/"manifest.json").write_text(json.dumps(out,separators=(",",":"))+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("fixture","counts","target"):
        p.add_argument(k,type=Path)
    p.add_argument("carrier",choices=("H","scale"))
    a=p.parse_args()
    main(a.fixture,a.counts,a.target,a.carrier)
