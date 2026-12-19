#!/usr/bin/env python3
"""Reuse only the authenticated ungated Spin(9) trial for a new normal gate."""

from argparse import ArgumentParser
import json
from pathlib import Path

from verify_frozen_opposite_pair_gpu_projector import check,sha


def rebind(source,new,old,old_stage,grade):
    tag=f"g{grade}.labels.json"
    raw=(source/"manifest.json").read_bytes()
    stage=json.loads(raw)
    sector=stage["sector"]
    assert stage["exponent"]==1 and sector in ("Einstein","Rarita") and stage["carrier"]=="H"
    assert len(stage["bands"])==1 and "linear_inventory_sha256" in stage
    band=stage["bands"][str(grade)]
    prior=(old/"plan.json").read_bytes()
    seal=(old/"verified.json").read_bytes()
    old_plan=json.loads(prior)
    old_seal=json.loads(seal)
    assert old_plan["source_stage_sha256"]==sha((old_stage/"manifest.json").read_bytes())
    assert old_seal["plan_sha256"]==sha(prior) and old_seal["rank_matches_independent_characteristic_zero_ceiling"]
    assert (old_plan["sector"],old_plan["grade"],old_plan["carrier"])==(sector,grade,"H")
    # The devices projected the same carrier addresses at the same Cartan
    # weight. Old gates and their polynomial result are not reused.
    a,b=(json.loads((d/tag).read_bytes()) for d in (old_stage,source))
    assert a["word_frame_addresses"]==b["word_frame_addresses"]
    assert {tuple(x) for x in a["rows"] if x[0]<4}=={tuple(x) for x in b["rows"] if x[0]<4}
    assert old_plan["ungated_dimension"]==band["ungated_dimension"]==old_seal["ungated_rank"]
    assert old_plan["rows"]==band["columns"]
    assert old_plan["source_labels_sha256"]==sha((old_stage/tag).read_bytes())
    new.mkdir(exist_ok=False,parents=True)
    for k in ("input.bin","plan.bin","projected.bin","gpu.log"):
        (new/k).symlink_to((old/k).resolve(strict=True))
    meta=dict(old_plan,source_stage_sha256=sha(raw),
              source_labels_sha256=sha((source/tag).read_bytes()),
              polynomial_dimension=band["polynomial_dimension"],
              ungated_reuse_plan_sha256=sha(prior),
              ungated_reuse_seal_sha256=sha(seal),
              prior_normal_gate_reused=False)
    (new/"plan.json").write_text(json.dumps(meta,sort_keys=True,indent=2)+"\n")
    check(source,new,True)
    ver=json.loads((new/"verified.json").read_bytes())
    assert ver["projected_source_sha256"]==old_seal["projected_source_sha256"]


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("source","out","prior","prior_stage"):
        p.add_argument(k,type=Path)
    p.add_argument("--grade",type=int,required=True)
    a=p.parse_args()
    rebind(a.source,a.out,a.prior,a.prior_stage,a.grade)
