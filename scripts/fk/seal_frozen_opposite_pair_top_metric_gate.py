#!/usr/bin/env python3
"""Certify the unavoidable top cross-metric rank in the quadratic matter packets."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from seal_frozen_universal_pair_kernels import solve
from stage_frozen_universal_orthogonal_pair import PIN


def read(path):
    return json.loads(path.read_bytes())


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def run(root,count):
    assert digest(count)==PIN
    cv=read(count)["cases"]
    env=read(root/"divided-target-envelope.json")["sections"]
    result={}
    for sector,r in (("Einstein",29),("Rarita",30)):
        two=next(x["packets"] for x in cv if x["sector"]==sector and x["multiplier_momentum_degree"]==2)
        h=two["H"]["matter"]; s=two["scale"]["matter"]
        active=[b for b in h["bands"] if b["covariant_inputs"]]
        assert max(b["PBW_degree"] for b in active)==r
        assert max(b["PBW_degree"] for b in s["bands"] if b["covariant_inputs"])<r+1
        source=active[-1]; assert source["PBW_degree"]==r
        n=source["covariant_inputs"]
        name=f"{sector}-opposite-degree2-g{r}"
        stage=root/name/"manifest.json"
        m=root/f"{name}-top-metric-v2/receipt.json"
        g=root/f"{name}-fourform/receipt.json"
        mr,gr=read(m),read(g)
        assert mr["stage_sha256"]==gr["stabilizer_basis_sha256"]==digest(stage)
        assert mr["opposite_pair"] and gr["opposite_pair_polynomial_values"]
        assert mr["passive_fibre_only"]==gr["passive_coefficient_fibre_only"]==16
        assert mr["metric_PBW_only"]==r+1 and gr["PBW_input_degrees"]==[r]
        band=next(b for b in env[sector]["bands"] if b["PBW_degree"]==r+1)
        cap=band["metric_one_missing_radical"]+band["metric_one_dual_null_leg"]
        assert cap==2
        checks={}
        for p in (257,509):
            M=mr["fields"][str(p)]; G=gr["fields"][str(p)]
            assert M["rank"]==cap and M["columns"]==n
            rows_file=g.parent/f"rows-{p}.json"
            assert digest(rows_file)==G["row_payload_sha256"]
            rows=[{int(i):v for i,v in z.items()} for z in read(rows_file)["entries_by_literal_row"]]
            kernels=[dict(q) for q in M["kernel_sparse_columns"]]
            mapped=[{i:x for i,k in enumerate(kernels) if (x:=sum(k.get(j,0)*v for j,v in d.items())%p)} for d in rows]
            hit=solve(mapped,len(kernels),p)
            checks[str(p)]={"metric_rank":M["rank"],"fourform_rank_before_metric_condition":G["rank"],
                            "fourform_rank_after_metric_condition":hit["rank"]}
        result[sector]={"pure_matter_frame_highest_band":r,"metric_output_exterior_degree":r+1,
                        "metric_row_upper_bound_from_Spin9":cap,"exact_characteristic_zero_top_metric_rank":cap,
                        "exact_highest_band_nullity_after_top_metric":n-cap,
                        "total_quadratic_matter_dimension_before":h["covariant_inputs"]+s["covariant_inputs"],
                        "total_after_enforcing_top_metric":h["covariant_inputs"]+s["covariant_inputs"]-cap,
                        "input_sha256":{"stage":digest(stage),"metric":digest(m),"fourform":digest(g)},"field_checks":checks}
    return {"schema":"11d-frozen-quadratic-matter-top-metric-rank-v1","sectors":result,
            "whole_quadratic_matter_membership_decided":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","covariants","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=run(a.root,a.covariants)
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
