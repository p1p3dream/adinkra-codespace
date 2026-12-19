#!/usr/bin/env python3
"""Independently certify joint X5 minors from authenticated original shards."""

import argparse
import json
from pathlib import Path

import numpy as np

from certify_physical_x5_joint_block_minor import (
    PLAN_ROWS, PRIMES, READOUT, determinant, digest, mul, packed_entry, read_input,
    read_json, require, selection_columns, sparse_matrix,
)


def collect(root, manifest, files):
    sel=read_json(root/"selection.json")
    require(sel["contiguous_groups"]==44 and sel["selected_groups"]==list(range(44)),
            "not the complete frozen source selection")
    cols=selection_columns(manifest,44)
    groups={c:g for g,oo in cols.items() for c in oo}
    chosen={"leading":sel["leading"],"cubic":list(sel["cubic"])}
    for x in root.glob("joint/cubic/g*/cubic/cubic-g*-w*.json"):
        j=read_json(x)
        if j["word_start"]==0 and j["word_end_exclusive"]==j["word_count_total"]:
            chosen["cubic"].append({"group":j["group"],"path":str(x),
                                    "report_sha256":digest(x.read_bytes()),"rows_sha256":j["rows_sha256"]})
    # Pass externally archived reports only if they bind to the chosen
    # leading source group and their own checked raw Gaussian coefficients.
    for x in files:
        j=read_json(x)
        chosen["cubic"].append({"group":j["group"],"path":str(x),"report_sha256":digest(x.read_bytes()),
                                "rows_sha256":j["rows_sha256"]})
    parsed, metadata, artifacts={}, {}, {}
    for kind in chosen:
        for e in chosen[kind]:
            g=e["group"]
            if not Path(e["path"]).is_absolute():
                e={**e,"path":str(root / e["path"])}
            report,block=read_input(e,kind,cols[g])
            if (kind,g) in metadata:
                require(metadata[kind,g]["rows_sha256"]==report["rows_sha256"]
                        and all(metadata[kind,g][k]==report[k] for k in (
                            "plan_sha256","source_group_sha256","source_pbw_plan_sha256",
                            "source_sha256_by_lane","raw_terms_by_lane","word_count_total")),
                        "disagreeing replicate shards")
            else:
                metadata[kind,g]=report
                artifacts[kind,g]=(e["report_sha256"],e["rows_sha256"])
                parsed[kind,g]=block
        require(len({j["plan_sha256"] for (k,_),j in metadata.items() if k==kind})==1,
                f"nonuniform {kind} plans")
    for k,g in metadata:
        if k=="cubic":
            require(all(metadata["leading",g][s]==metadata["cubic",g][s] for s in (
                "source_group_sha256","source_pbw_plan_sha256","source_sha256_by_lane",
                "raw_terms_by_lane","word_count_total","physical_x5_readout_sha256")),
                "cubic independently computed a different source")
    return groups,parsed,artifacts


def apply(columns, coeff, p, rows):
    result=np.zeros((rows,2),np.int64)
    for j,(a,b) in coeff.items():
        require(max(a,b)<p and min(a,b)>=0,"noncanonical basis value")
        x,y=np.frombuffer(columns[j],dtype="<u4").reshape(rows,2).astype(np.int64).T
        require((x<p).all() and (y<p).all(),"rows contain an out-of-field input")
        # Products are < 2^60 and each expression contains only two
        # products before reduction, so signed int64 is exact here.
        result[:,0]=(result[:,0]+a*x-b*y)%p
        result[:,1]=(result[:,1]+a*y+b*x)%p
    return result


def certify(root, manifest_path, cubic):
    manifest=read_json(manifest_path)
    groups,data,shards=collect(root,manifest,cubic)
    leads=root/"leading"/"groups-0-43"
    joined=root/"joint"/"groups-0-43"
    fields=[]
    for p in PRIMES:
        leading=read_json(leads/f"p{p}-minor.json")
        basis=read_json(joined/f"p{p}-joint.json")
        piv=leading["columns"]
        free=[i for i in range(77) if i not in piv]
        lr=leading["minor_rows"]
        require(sorted(set(piv))==piv and len(set(lr))==len(piv)==leading["rank_lower_bound"],
                "unexpected pivot minor")
        source={c:data["leading",groups[c]][p,c] for c in range(77)}
        kernel={int(i):{int(j):tuple(z) for j,z in co.items()}
                for i,co in basis["leading_modular_kernel_vectors"].items()}
        require(sorted(kernel)==free,"kernel completeness not established")
        for i,co in kernel.items():
            require(all(co.get(j,(0,0))==((1,0) if j==i else (0,0)) for j in free)
                    and set(co)<=set(range(77)),"bad monic free coordinates")
            require(not apply(source,co,p,PLAN_ROWS["leading"]).any(),
                    "leading relation does not annihilate all original rows")
        support=sorted({i for co in kernel.values() for i,z in co.items() if any(z)})
        require(support==basis["cubic_support"],"unexpected cubic support")
        used_groups=sorted({groups[c] for c in support})
        for c in support:
            g=groups[c]
            claimed=basis["cubic_shards"][str(c)]
            require(tuple(claimed[k] for k in ("report_sha256","rows_sha256"))==shards["cubic",g],
                    "cubic rows differ from the published reduction")
        source_cubic={c:data["cubic",groups[c]][p,c] for c in support}
        residual=[apply(source_cubic,kernel[c],p,PLAN_ROWS["cubic"]) for c in free]
        cr=basis["cubic_residual_minor_rows"]
        cc=basis["cubic_residual_minor_kernel_cols"]
        require(len(set(cr))==len(set(cc)) and len(cc)==basis["cubic_kernel_restriction_rank"],
                "malformed cubic minor")
        L=[[packed_entry(source[j],r,p) for j in piv] for r in lr]
        C=[[tuple(map(int,residual[j][r])) for j in cc] for r in cr]
        dl,dc=determinant(L,p),determinant(C,p)
        require(any(dl) and any(dc) and list(dc)==basis["cubic_residual_minor_det_mod_prime"],
                "bad selected combined minor")
        extra=[free[j] for j in cc]
        # The determinant is in the column order [leading pivots, retained
        # free columns]. Subtracting pivot combinations from the free columns
        # leaves their determinant unchanged and zeros the upper-right block.
        fields.append({
            "prime":p,"joint_rank_lower_bound":len(piv)+len(extra),"column_order":piv+extra,
            "leading_rows":lr,"leading_block":sparse_matrix(L),"leading_det":list(dl),
            "cubic_rows":cr,"cubic_projected_block":sparse_matrix(C),"cubic_det":list(dc),
            "joint_det":list(mul(dl,dc,p)),"all_leading_rows_checked_for_kernel":PLAN_ROWS["leading"],
            "cubic_support":support,"cubic_group_digests":{g:shards["cubic",g] for g in used_groups},
        })
    return {
        "schema":"11d-physical-x5-full-raw-joint-minor-v1","source_columns":77,
        "readout_sha256":READOUT,"manifest_sha256":digest(manifest_path.read_bytes()),
        "selection_sha256":digest((root/"selection.json").read_bytes()),
        "exact_zero_joint_kernel_proved":any(f["joint_rank_lower_bound"]==77 for f in fields),
        "fields":fields,
    }


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("root",type=Path)
    a.add_argument("manifest",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("--cubic",type=Path,nargs="*",default=[])
    args=a.parse_args()
    r=certify(args.root.resolve(),args.manifest,[p.resolve() for p in args.cubic])
    with args.output.open("x") as f:
        f.write(json.dumps(r,separators=(",",":"))+"\n")
    print(json.dumps({"source_columns":77,
                     "joint_ranks":[e["joint_rank_lower_bound"] for e in r["fields"]],
                     "exact_zero_joint_kernel_proved":r["exact_zero_joint_kernel_proved"]}))
