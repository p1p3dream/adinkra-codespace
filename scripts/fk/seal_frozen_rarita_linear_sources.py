#!/usr/bin/env python3
"""Authenticate every normal-gated band of a linear matter source."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from apply_frozen_opposite_pair_metric_rows import source_bands


def seal(inventory, sector="Rarita"):
    o=inventory.parent
    if sector=="Rarita":
        names=("Rarita-linear-H14-16","Rarita-linear-H28","Rarita-linear-scale17-27",
               "Rarita-linear-scale29")
        grades=(18,20,22,24,26)
        count,n=15,1864
    else:
        assert sector=="Einstein"
        names=("Einstein-linear-H13-15","Einstein-linear-H27","Einstein-linear-scale18-28")
        grades=(17,19,21,23,25)
        count,n=14,628
    src=[o/x for x in names]
    device=[(o/f"{sector}-linear-H{g}-stage",o/f"{sector}-linear-H{g}-GPU") for g in grades]
    sha=lambda x:sha256(x.read_bytes()).hexdigest()
    sig=sha(inventory)
    for q in src+[a for a,b in device]:
        z=json.loads((q/"manifest.json").read_bytes())
        assert z["exponent"]==1 and z["linear_inventory_sha256"]==sig
    for s,g in device:
        z=json.loads((g/"plan.json").read_bytes())
        assert z["prior_normal_gate_reused"] is False and "ungated_reuse_seal_sha256" in z
    bands=source_bands(sector,src,device)
    assert len(bands)==count and sum(q[4] for q in bands)==n
    return dict(schema=f"11d-linear-{sector}-matter-source-provenance-v1",linear_inventory_sha256=sig,
                source_bands=[list(q[:2]) for q in bands],source_hashes=[list(q[-2:]) for q in bands],
                staged_manifests={x.name:sha(x/"manifest.json") for x in src+[s for s,g in device]},
                gpu_verification_receipts={g.name:sha(g/"verified.json") for s,g in device})


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("inventory",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--sector",default="Rarita",choices=("Einstein","Rarita"))
    a=p.parse_args()
    z=seal(a.inventory,a.sector)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
