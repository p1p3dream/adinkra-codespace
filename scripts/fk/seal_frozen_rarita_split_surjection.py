#!/usr/bin/env python3
"""Certify full Rarita-packet reachability using a nested source subspace."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_frozen_opposite_pair_membership import determinant, elimination
from seal_frozen_opposite_pair_three_curvatures import seal as seal_three_curvatures


def run(full,partial):
    p=257
    small=seal_three_curvatures(partial)
    x=small["fields"][str(p)]
    assert small["sector"]=="Rarita" and small["row_counts"]==[176,42,96]
    assert x["Rarita_after_both_other_curvatures_zero"]==96
    md0=json.loads((partial[0]/"receipt.json").read_bytes())
    old={tuple(k):v for k,v in zip(md0["source_bands"],md0["source_hashes"],strict=True)}
    roots=[full/k for k in ("metric","fourform")]
    raw=[(r/"receipt.json").read_bytes() for r in roots]
    a,b=map(json.loads,raw)
    assert a["source_bands"]==b["source_bands"] and a["source_hashes"]==b["source_hashes"]
    assert a["sector"]==b["sector"]=="Rarita"
    promoted={tuple(k):v for k,v in zip(a["source_bands"],a["source_hashes"],strict=True)}
    assert all(promoted[k]==v for k,v in old.items())
    # The smaller source consists of exactly the same sealed source bands,
    # not merely modules with the same dimensions. Its rank-96 slice stays
    # available in the larger domain.
    C=np.zeros((218,2663),dtype=np.int64)
    offset=0
    for d,q,n in zip(roots,(a,b),(176,42),strict=True):
        data=(d/f"rows-{p}.json").read_bytes()
        report=q["fields"][str(p)]
        assert report["columns"]==2663 and sha256(data).hexdigest()==report["matrix_sha256"]
        R=json.loads(data)
        assert len(R)==n
        for row,k in zip(R,range(offset,offset+n),strict=True):
            for j,v in row.items():
                C[k,int(j)]=v
        offset+=n
    _,pivot=elimination(C,p)
    assert len(pivot)==218
    det=determinant(C[:,pivot],p)
    assert det
    return dict(schema="11d-frozen-rarita-matter-packet-exact-nested-surjection-v1",
                prime=p,source_columns=2663,metric_and_fourform_rank=218,
                metric_and_fourform_minor_columns=pivot,metric_and_fourform_minor_det_mod_p=det,
                Rarita_curl_rank_in_nested_zero_metric_and_fourform_kernel=96,
                full_curvature_rank_over_Qi=314,normalized_target_membership_over_Qi=True,
                source_subspace_identity_verified=True,partial_receipts_sha256=small["receipt_sha256"],
                full_metric_fourform_receipts_sha256=[sha256(v).hexdigest() for v in raw],
                independent_frozen_K_claim=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("full",type=Path)
    p.add_argument("metric_small",type=Path)
    p.add_argument("fourform_small",type=Path)
    p.add_argument("rarita_small",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    z=run(a.full,[a.metric_small,a.fourform_small,a.rarita_small])
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True);f.write("\n")
    print({k:z[k] for k in ("metric_and_fourform_rank","full_curvature_rank_over_Qi")},flush=True)
