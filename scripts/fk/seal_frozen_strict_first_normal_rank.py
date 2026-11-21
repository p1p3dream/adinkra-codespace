#!/usr/bin/env python3
"""Authenticate GPU ranks and independent nonzero minors of all top blocks."""

import argparse
import hashlib
import json
from pathlib import Path

from stage_frozen_strict_first_normal_rank import fock_action


def complete_fock_checks():
    # Exact signed permutation actions, including the imaginary part.
    ds=[fock_action(1<<a) for a in range(16)]
    count=0
    def mul(a,b):
        return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    for a,(sa,ma,pa) in enumerate(ds):
        for b,(sb,mb,pb) in enumerate(ds):
            for k in range(256):
                i,j=ma[mb[k]],mb[ma[k]]
                assert i==j==(k^sa^sb)
                x=mul(pa[mb[k]],pb[k])
                y=mul(pb[ma[k]],pa[k])
                assert (x[0]+y[0],x[1]+y[1])==(2*int(a==b),0)
                count+=1
    return count


def check(root):
    mfile=root/"manifest.json"
    m=json.loads(mfile.read_bytes())
    inputs={name:digest for digest,name in (s.split() for s in (root/"gpu-inputs.sha256").read_text().splitlines())}
    assert len(inputs)==len(m["case_files"])==32
    assert m["prime"]==257
    assert len(m["coset_representatives"])==16
    assert m["zero_module_rows"]==9
    cases=[]
    for item in m["case_files"]:
        f=item["file"]
        b=(root/f).read_bytes()
        assert hashlib.sha256(b).hexdigest()==item["sha256"]==inputs[f]
        r=json.loads((root/f"gpu-{f}.log").read_bytes())
        assert (r["rows"],r["columns"],r["prime"],r["rank"])==(1920,576,257,576)
        assert item["i_root"] in (16,241)
        w=None
        if item["case"]=="plus":
            w=json.loads((root/f"minor-{f}.json").read_bytes())
            assert w["prime"]==257 and w["rank"]==576
            assert 0<w["pivot_minor_value"]<257
            rr=w["pivot_rows"]
            assert len(rr)==len(set(rr))==576 and sorted(rr)==rr and max(rr)<1920
        cases.append({**item,"GPU":r,"independent_minor":w})
    assert sum(c["independent_minor"] is not None for c in cases)==16
    active_rank=16*576
    return {
        "schema":"11d-strict-first-normal-top-active-rank-seal-v1",
        "scope":"Complete active-Clifford rank of the first normal obstruction on the top transverse strict matter potentials.",
        "input_operator_sha256":m["input_operator_sha256"],
        "stage_manifest_sha256":hashlib.sha256(mfile.read_bytes()).hexdigest(),
        "gpu_binary_sha256":(root/"gpu-sparse.sha256").read_text().split()[0],
        "clifford_anticommutator_basis_cells_checked":complete_fock_checks(),
        "independently_verified_square_pivot_minors":16,
        "exact_rank_on_minimal_active_Clifford_module":active_rank,
        "number_of_columns_on_minimal_active_Clifford_module":36*256,
        "exact_rank_on_full_regular_active_Clifford_module":active_rank*256,
        "top_transverse_first_normal_lift_kernel_dimension":0,
        "GPU_summed_elimination_event_seconds":sum(c["GPU"]["solve_event_seconds"] for c in cases),
        "cases":cases,
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(check(a.root),indent=2,sort_keys=True)+"\n")
