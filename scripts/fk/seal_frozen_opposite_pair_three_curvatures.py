#!/usr/bin/env python3
"""Replay the matched metric, G4, and strict Rarita rows of one frozen source."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from seal_frozen_universal_pair_kernels import solve


SCHEMAS = (
    "11d-frozen-opposite-pair-literal-metric-separating-rows-v1",
    "11d-frozen-opposite-pair-literal-fourform-separating-rows-v1",
    "11d-frozen-opposite-pair-literal-strict-Rarita-rows-v1",
)


def seal(dirs):
    raw=[(d/"receipt.json").read_bytes() for d in dirs]
    blocks=list(map(json.loads,raw))
    assert [b["schema"] for b in blocks]==list(SCHEMAS)
    for k in ("sector","source_bands","source_hashes"):
        assert all(b[k]==blocks[0][k] for b in blocks)
    metric,G4,rarita=blocks
    assert rarita["complete_selected_Rarita_row_set"] and rarita["literal_potential_kept_before_D"]
    assert rarita["strict_trace_inverse_entries_checked"]==5280
    sec=metric["sector"]
    sizes=[len(metric["row_labels"]),len(G4["rows"]),len(rarita["rows"])]
    assert sizes==([68,17,36] if sec=="Einstein" else [176,42,96])
    assert all(t["fields"].keys()==metric["fields"].keys() for t in blocks)
    M=metric["partial_source_metric_rank_over_Qi"]
    assert M==sum(metric["metric_upper_bound_by_PBW_grade"].values())
    fields={}
    for p in map(int,metric["fields"]):
        N=metric["fields"][str(p)]["columns"]
        groups=[]
        for d,b,n in zip(dirs,blocks,sizes,strict=True):
            data=(d/f"rows-{p}.json").read_bytes()
            f=b["fields"][str(p)]
            assert sha256(data).hexdigest()==f["matrix_sha256"] and f["columns"]==N
            rows=[{int(j):v for j,v in r.items()} for r in json.loads(data)]
            assert len(rows)==n and all(0<=j<N and 0<v<p for r in rows for j,v in r.items())
            assert solve(rows,N,p)["rank"]==f["rank"]
            groups.append(rows)
        A=solve(groups[0]+groups[1],N,p)["rank"]
        B=solve(groups[0]+groups[1]+groups[2],N,p)["rank"]
        assert int(metric["fields"][str(p)]["rank"])==M<=A<=B
        fields[str(p)]={"source_columns":N,"metric_rank":M,"metric_G4_rank":A,
                        "three_curvature_rank":B,"matter_after_zero_metric":B-M,
                        "Rarita_after_both_other_curvatures_zero":B-A}
    return {
        "schema":"11d-frozen-opposite-pair-partial-three-curvature-join-v1",
        "sector":sec,"row_counts":sizes,"source_bands":metric["source_bands"],
        "receipt_sha256":[sha256(x).hexdigest() for x in raw],
        "exhausts_output_separating_coordinates":True,
        "exhausts_polynomial_source_bands":False,"fields":fields,
        "exact_metric_rank_over_Qi":M,
        "matter_after_zero_metric_characteristic_zero_rank_lower_bound":max(
            v["matter_after_zero_metric"] for v in fields.values()),
        "requested_target_membership_decided":False,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("metric","fourform","rarita","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=seal([a.metric,a.fourform,a.rarita])
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True);f.write("\n")
    print(z["sector"],z["fields"],flush=True)
