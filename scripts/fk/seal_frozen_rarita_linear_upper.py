#!/usr/bin/env python3
"""Verify the coupled, complete upper-Rarita block for the linear test."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_frozen_opposite_pair_membership import determinant, elimination


def seal(metric,G,rs,target,counts):
    dirs=(metric,G,rs)
    raw=[(q/"receipt.json").read_bytes() for q in dirs]
    M,A,V=map(json.loads,raw)
    for val in (M,A,V):
        assert val["sector"]=="Rarita" and val["source_bands"]==[[28,"H"],[29,"scale"]]
        assert val["source_hashes"]==M["source_hashes"]
    sig=counts.read_bytes()
    inv=next(x for x in json.loads(sig)["cases"] if x["sector"]=="Rarita")
    for k,name in enumerate(("H28","scale29")):
        stage=(counts.parent/f"Rarita-linear-{name}"/"manifest.json").read_bytes()
        expected=max(x["PBW_degree"] for x in inv["packets"][["H","scale"][k]]["matter"]["bands"] if x["covariant_inputs"])
        s=json.loads(stage)
        assert s["exponent"]==1 and s["linear_inventory_sha256"]==sha256(sig).hexdigest()
        assert list(s["bands"].keys())==[str(expected)] and sha256(stage).hexdigest()==M["source_hashes"][k][0]
    tm=target.read_bytes()
    y=json.loads(tm)
    assert y["inputs"]["fourform_labels"]==A["readout_sha256"]
    assert y["inputs"]["rarita_labels"]==V["readout_sha256"]==M["readout_sha256"]
    rows=(M["row_labels"],A["rows"],V["rows"])
    # h has at most one charge on the frame, zero on scale; G4 has
    # three/two and Rarita has four/three. No lower source band can
    # reach these output degrees at this multiplier exponent.
    lim=(29,31,32)
    chosen=[tuple(i for i,row in enumerate(z) if row[0].bit_count()==r)
            for z,r in zip(rows,lim,strict=True)]
    assert list(map(len,chosen))==[10,1,1]
    assert chosen[2]==(0,)
    results={}
    for p in (257,509):
        X=np.zeros((12,52),dtype=np.int64)
        i=0
        for d,z,L in zip(dirs,(M,A,V),chosen,strict=True):
            raw_rows=(d/f"rows-{p}.json").read_bytes()
            assert sha256(raw_rows).hexdigest()==z["fields"][str(p)]["matrix_sha256"]
            C=json.loads(raw_rows)
            assert z["fields"][str(p)]["columns"]==52
            for l in L:
                for k,v in C[l].items():X[i,int(k)]=v
                i+=1
        _,piv=elimination(X,p)
        rr=elimination(X[:,piv].T,p)[1]
        witness=determinant(X[np.ix_(rr,piv)],p)
        assert witness and len(rr)==len(piv)
        z={"rank":len(piv),"minor_det_mod_p":witness,"minor_rows":rr,"minor_columns":piv}
        if p==y["prime"]:
            s=y["sections"]["Rarita"]
            t=[s["metric_matter_packet"][j] for j in chosen[0]]
            t+=[s["fourform_matter_packet"][j] for j in chosen[1]]
            # The last Rarita row in the complete envelope is the unique
            # degree-32 Rarita row used in this canary.
            assert V["rows"][0][0].bit_count()==32
            t+=[s["rarita_matter_packet"][-1]]
            assert not any(t[:-2]) and t[-1]==1
            z["rank_with_normalized_target"]=len(elimination(np.column_stack((X,t)),p)[1])
            z["target_last_two_entries"]=t[-2:]
        results[str(p)]=z
    exact=any(z["rank"]==12 for z in results.values())
    return dict(schema="11d-frozen-linear-Rarita-uppermost-matter-join-v1",
                source_columns=52,output_PBW_degrees=lim,block_row_counts=list(map(len,chosen)),
                fields=results,upper_block_has_characteristic_zero_surjection=exact,
                full_linear_Rarita_membership_decided=False,
                curvature_receipts_sha256=[sha256(z).hexdigest() for z in raw],
                linear_inventory_sha256=sha256(sig).hexdigest(),normalized_target_sha256=sha256(tm).hexdigest())


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("metric","fourform","rarita","target","counts","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=seal(a.metric,a.fourform,a.rarita,a.target,a.counts)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True);f.write("\n")
    print(z["fields"],flush=True)
