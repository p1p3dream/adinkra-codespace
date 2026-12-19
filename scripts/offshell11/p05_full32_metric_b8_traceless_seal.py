#!/usr/bin/env python3
"""Verify and bind the saved symmetric-traceless B8 frontier without rerunning it."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_scalar_seal import determinant, digest

D,P=B.D,B.P


def run_result(log):
    t=log.read_text().splitlines()
    seconds=next(float(x.split()[0]) for x in t if " real " in x)
    rss=next(int(x.split()[0]) for x in t if "maximum resident set size" in x)
    return dict(seconds=seconds,rss_bytes=rss,sha256=digest(log))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("partial",type=Path)
    p.add_argument("--log",type=Path,action="append",default=[])
    p.add_argument("--run",type=Path,action="append",default=[])
    x=p.parse_args()
    chart=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    scalar=D.R.DIR/"p05_full32_metric_b8_scalar_block-20261203.json"
    family=D.R.DIR/"p05_full32_metric_b8_fierz_family-20261203.json"
    sr=json.loads(scalar.read_bytes())
    j=json.loads(x.partial.read_bytes())
    assert j["scalar_sha256"]==digest(scalar)
    assert j["chart_sha256"]==digest(chart)
    assert sr["modular_top"]["bound_fierz_family_sha256"]==digest(family)
    for i in j["inventory"]:
        if "right_slice_before_two_traces" in i:
            i["right_slice_after_two_traces"]=i.pop("right_slice_before_two_traces")
    assert j["inventory"]==json.loads(json.dumps(B.inventory()))
    cnt={''.join(map(str,b["highest_weight"])):b["pairings"] for b in j["inventory"]}
    completion={b["weight"]:len(b["columns"]) for b in j["blocks"]}
    assert len(completion)==len(j["blocks"])
    assert all(n<=cnt[h] for h,n in completion.items())
    groups=Counter()
    for h,c in cnt.items():groups[h[0]]+=c
    cols=[c for b in j["blocks"] for c in b["columns"]]
    j["control_and_ranks"]=tests=B.rollup(cols,sr)
    A=np.asarray(cols,dtype=np.int64).T
    scalar_cols=np.asarray([c for b in sr["modular_top"]["scalar_top_blocks"] for c in b["columns"]],dtype=np.int64).T
    joint=np.column_stack((scalar_cols,A))
    r=np.asarray(sr["modular_top"]["corrected_r"],dtype=np.int64)
    assert A.shape==(42,sum(completion.values())) and not r[:7].any()
    fm=B.family(sr)
    K=np.asarray(tests["joint_mod_kernel"],dtype=np.int64)
    L=joint@K%P
    assert not L[:7].any()
    Cf=np.column_stack((joint,fm))
    Lf=Cf@np.asarray(tests["joint_control_mod_kernel"],dtype=np.int64)%P
    assert not Lf[:7].any()
    expected={
        "symmetric":A,"symmetric_diag":A[:7],
        "symmetric_with_trace_subtracted_controls":np.column_stack((A,fm)),
        "trace_subtracted_controls":fm,
        "joint":joint,"joint_diag":joint[:7],"joint_with_r":np.column_stack((joint,r)),
        "joint_cancelled":L,"joint_cancelled_with_r":np.column_stack((L,r)),
        "joint_with_controls":np.column_stack((joint,fm)),
        "joint_with_controls_diag":np.column_stack((joint[:7],fm[:7])),
        "joint_with_controls_and_r":np.column_stack((joint,fm,r)),
        "joint_with_controls_cancelled":Lf,
        "joint_with_controls_cancelled_with_r":np.column_stack((Lf,r))}
    for k,m in expected.items():
        v=tests[k]
        assert determinant(m[np.ix_(v["rows"],v["cols"])],P)==v["determinant"]
    for b in j["blocks"]:
        pr=b["proof"]
        ch=pr.get("R_copy_normalization")
        if ch:
            K=np.array(ch["change_matrix"],dtype=np.int64)
            O=np.array(ch["original_highest_copy_gram"],dtype=np.int64)
            assert np.array_equal((K@O@K.T)%P,np.diag(ch["unit_pivots"]))
            assert all(ch["unit_pivots"])
        if not pr.get("block_capped"):
            assert pr["R_pivot_elimination_work"]<=15_000_000
            assert pr["E_moves"]<=15_000_000
        assert pr["R_retained_sparse_entries"]<=2_000_000 and pr["E_retained_path"]<=2_000_000
    maximum=tests["joint_with_controls"]["rank"]
    surprise=maximum==42
    done=set(completion)
    j.update(receipt_kind="unit_full_chart" if surprise else "capped_frontier_no_full_decision",
        input_sha256={f.name:digest(f) for f in [chart,scalar,family,Path(__file__),Path(B.__file__),
                      Path(B.__file__).with_name("p05_full32_metric_top_chart.cpp"),*x.run]},
        first_coordinate_pairings=dict(groups),partial_input_sha256=digest(x.partial),
        runs={k.name:run_result(k) for k in x.log},
        literal_complete_or_partial_columns=len(cols),
        complete_types=[h for h in completion if completion[h]==cnt[h]],
        partial_types=[h for h in completion if completion[h]<cnt[h]],
        unseen_or_empty_types=[h for h in cnt if h[0]!="1" and h not in done],
        trace_subtracted_family=fm.tolist(),
        char_zero_symmetric_top_rank_lower_bound=tests["symmetric"]["rank"],
        char_zero_joint_top_rank_lower_bound=tests["joint"]["rank"],
        char_zero_full_chart_certified=surprise,
        scope="A rank below 42 is a finite-field frontier only. No modular membership or rank inequality is an exact inclusion or exclusion without the appropriate characteristic-zero bound.")
    print(json.dumps(j,indent=2))


if __name__=="__main__":
    main()
