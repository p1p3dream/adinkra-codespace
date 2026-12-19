#!/usr/bin/env python3
"""Extend the certified early joint result while its six exact G4 relations exhaust the kernel."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from extend_ordinary_weyl_null_prime_replay import rows
from continue_ordinary_null_joint_from_fourform import write
from replay_ordinary_null_weyl_dependencies import sha


def obj(p):
    return json.loads(p.read_text())


def main():
    a=ArgumentParser(description=__doc__)
    for k in ("early_seal","early_g4","new_g4","output"):a.add_argument(k,type=Path)
    a.add_argument("row_roots",nargs="+",type=Path)
    arg=a.parse_args()
    e=obj(arg.early_seal)
    b=obj(arg.early_g4)
    c=obj(arg.new_g4)
    assert e["schema"]=="11d-exact-direct-ordinary-null-early-joint-certificate-v1"
    assert b["weyl_seal_sha256"]==e["weyl_seal_sha256"]==c["weyl_seal_sha256"]
    assert c["scale_completed_route_sha256"]==b["scale_completed_route_sha256"]
    assert set(b["covered_free_columns"])<=set(c["covered_free_columns"])
    vectors=lambda x:{q["free_column"]:q["vector"] for q in x["vectors"]}
    assert not c["failed_projected_lifts"] and vectors(b)==vectors(c)
    p=1073741783
    f=c["fields"][str(p)]
    piv=f["pivot_free_columns"]
    assert set(c["covered_free_columns"])-set(piv)==set(vectors(c))
    blocks=[]
    for j in piv:
        root,=(r for r in arg.row_roots if (r/f"dep{j}/sealed.json").is_file())
        arr,h=rows(root/f"dep{j}",p,0)
        assert h==c["per_basis_measurement"][str(j)]["projections"][str(p)]
        blocks.append(arr)
    selected=np.stack(blocks,axis=1)[f["buckets"]]
    rr,cc,d=rank(selected,p)
    assert rr==cc==list(range(len(piv))) and any(d) and d==f["determinant"]
    assert len(cc)+len(vectors(c))==len(c["covered_free_columns"])
    n=e["weyl_rank"]+len(c["covered_free_columns"])
    k=e["weyl_rank"]+len(cc)+e["rarita_rank_on_early_G4_kernel"]
    assert n-k==len(e["independent_kernel_basis_on_measured_directions"])
    write(arg.output,{"schema":"11d-ordinary-null-exact-extended-joint-certificate-v1",
                      "subspace_dimension":n,"rank_on_subspace":k,"rank_lower_bound_on_full_77":k,
                      "kernel_basis":e["independent_kernel_basis_on_measured_directions"],
                      "curvature_image_in_coupled_Euler":e["combined_kernel_physical_curvature_image_in_coupled_Euler"],
                      "fourform_projected_minor":f,"g4_rank_report_sha256":sha(arg.new_g4),
                      "earlier_exact_joint_sha256":sha(arg.early_seal),
                      "scope":"No new kernel directions entered the certified larger null subspace. Not an off-shell result."})
    print(f"Exact ordinary null joint rank {k} on {n} independent source directions")


if __name__=="__main__":
    main()
