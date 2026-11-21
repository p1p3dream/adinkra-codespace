#!/usr/bin/env python3
"""Bind metric and four-form rows on identical compact frozen source bands."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from seal_frozen_universal_pair_kernels import solve


def seal(metric,fourform):
    mr,fr=[(q/"receipt.json").read_bytes() for q in (metric,fourform)]
    a,b=map(json.loads,(mr,fr))
    assert a["schema"]=="11d-frozen-opposite-pair-literal-metric-separating-rows-v1"
    assert b["schema"]=="11d-frozen-opposite-pair-literal-fourform-separating-rows-v1"
    assert a["sector"]==b["sector"] and a["source_bands"]==b["source_bands"]
    assert a["source_hashes"]==b["source_hashes"]
    metric_rank=a["partial_source_metric_rank_over_Qi"]
    assert metric_rank==sum(a["metric_upper_bound_by_PBW_grade"].values())
    fields={}
    assert a["fields"].keys()==b["fields"].keys() and a["fields"]
    for p in sorted(map(int,a["fields"])):
        z=[]
        for q,s,l in ((metric,a,a["row_labels"]),(fourform,b,b["rows"])):
            t=s["fields"][str(p)]
            raw=(q/f"rows-{p}.json").read_bytes()
            assert sha256(raw).hexdigest()==t["matrix_sha256"]
            rows=[{int(i):v for i,v in row.items()} for row in json.loads(raw)]
            assert len(rows)==len(l)
            assert all(0<=i<t["columns"] and 0<v<p for row in rows for i,v in row.items())
            assert solve(rows,t["columns"],p)["rank"]==t["rank"]
            z.append((rows,t["columns"]))
        assert z[0][1]==z[1][1] and a["fields"][str(p)]["rank"]==metric_rank
        n=z[0][1]
        stacked=solve(z[0][0]+z[1][0],n,p)
        fields[str(p)]={"columns":n,"metric_rank":metric_rank,
                        "full_metric_and_fourform_rank":stacked["rank"],
                        "fourform_rank_on_metric_zero_kernel":stacked["rank"]-metric_rank}
    return {
        "schema":"11d-frozen-opposite-pair-partial-metric-fourform-join-v1",
        "sector":a["sector"],
        "operands_sha256":{k:sha256(x).hexdigest() for k,x in (("metric",mr),("fourform",fr))},
        "source_bands":a["source_bands"],
        "fields":fields,"exact_metric_rank_over_Qi":metric_rank,
        "characteristic_zero_rank_lower_bound_on_fourform_at_zero_metric":max(
            t["fourform_rank_on_metric_zero_kernel"] for t in fields.values()),
        "rarita_curl_included":False,"full_frozen_source_membership_decided":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for n in ("metric","fourform","out"):
        p.add_argument(n,type=Path)
    a=p.parse_args()
    result=seal(a.metric,a.fourform)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True); f.write("\n")
    print(result)
