#!/usr/bin/env python3
"""Replace exactly the eight mixed-chart source columns and replay the joint rank."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from struct import pack

from audit_physical_x5_gauge_channels import case, collect, read_columns, load_refinement, refinement_case
from certify_physical_x5_joint_block_minor import PRIMES, READOUT, digest, read_input, require


def words_sha(terms):
    words=sorted({tuple(t["intermediate_pbw_word_simple_roots"]) for t in terms})
    h=sha256(b"adynkra-11d-second-momentum-full-pbw-plan-v1\0")
    label=b"10001"
    h.update(pack("<Q",len(label)));h.update(label);h.update(pack("<Q",len(words)))
    for i,w in enumerate(words):
        h.update(pack("<QQ",i,len(w)));h.update(bytes(w))
    return len(words),h.hexdigest()


def check(root, cert_path, corrected, extra, refine=(), pilot=None):
    manifest=root/"p3-production-manifest.json"
    groups,data,shards=collect(root,json.loads(manifest.read_bytes()),extra)
    cert=json.loads(cert_path.read_bytes())
    require(cert["schema"]=="11d-B5-10001-reciprocal-corrected-v1"
            and cert["affected_global_columns"]==list(range(15,23)), "wrong correction certificate")
    parsed={}
    routes=cert["corrected_routes"]
    for i,w in enumerate(routes):
        require(w["mode"]==["trace","symmetric-traceless"][i] and w["raising_residuals"]==[0]*5,
                "wrong exact reciprocal branch")
        # serde emits this payload as compact UTF-8.
        order=("symmetric_momentum_ordinal","momentum_pair","momentum_weight","intermediate_weight",
               "intermediate_basis_index","intermediate_pbw_word_simple_roots","primitive_coefficient")
        terms=[{k:t[k] for k in order} for t in w["terms"]]
        payload=json.dumps([cert["schema"],w["mode"],terms],separators=(",",":"),ensure_ascii=False).encode()
        require(digest(payload)==w["digest"],"corrected reciprocal coefficients changed")
    selected={}
    for kind in ("leading","cubic"):
        for f in sorted((corrected/kind).glob("*.json")):
            raw=f.read_bytes()
            h=json.loads(raw)
            key=(kind,h["group"])
            require(len(h["ordinals"])==1 and h["ordinals"][0] in range(15,23)
                    and key not in parsed,"unexpected repaired shard or duplicate")
            c=h["ordinals"][0]
            g=groups[c]
            route=routes[(c-15)%2]
            n,d=words_sha(route["terms"])
            require(h["source_momentum_chart"]=="corrected-B5-10001"
                    and h["source_reciprocal_sha256"]==route["digest"]
                    and h["source_pbw_plan_sha256"]==d and h["word_count_total"]==n,
                    "repaired shard is not from the certified B5 momentum plan")
            require(h["resident_leading_hook"] and h["resident_cubic_hook"], "not resident exact route")
            require(h["group"]==g and h["frozen_group_ordinals"]==[c],"wrong frozen group")
            entry={"path":str(f),"group":g,"report_sha256":digest(raw),"rows_sha256":h["rows_sha256"]}
            h,v=read_input(entry,kind,(c,))
            parsed[key]=h
            data[key]=v
            shards[key]=(entry["report_sha256"],entry["rows_sha256"])
            selected[key]=entry
    expected={(k,groups[j]) for j in range(15,23) for k in ("leading","cubic")}
    require(set(parsed)==expected,"missing repaired source reports")
    for c in range(15,23):
        a,b=(parsed[k,groups[c]] for k in ("leading","cubic"))
        require(all(a[k]==b[k] for k in ("source_group_sha256","source_sha256_by_lane",
            "source_reciprocal_sha256","source_pbw_plan_sha256","raw_terms_by_lane")),
            "repaired bands are not the same source")
    present=list(range(77))
    require(all(("cubic",groups[j]) in data for j in present),"uncovered cubic columns")
    refined,seal,added=load_refinement(refine,pilot,root,groups,
        {g:e for (kind,g),e in selected.items() if kind=="leading"})
    fields=[]
    for p in PRIMES:
        L=read_columns("leading",groups,data,present,p)
        C=read_columns("cubic",groups,data,present,p)
        out=[]
        for ds,zeros in [((1,),None),((2,),None),((5,),None),((2,5),None),
                         ((1,2,5),[0,1]),((0,1,2,3,4,5),None)]:
            q=case(L,C,p,present,ds,zeros)
            if refined and (ds==(2,5) or zeros==[0,1]):
                refinement_case(q,L,C,p,present,refined)
            out.append(q)
            print(p,ds,q["leading_modular_rank"],q["joint_rank_lower_bound"],
                  q.get("joint_rank_with_fused_lowest_refinement_lower_bound"),flush=True)
        fields.append({"prime":p,"cases":out})
    return {"schema":"11d-physical-x5-B5-repaired-family-rank-v1",
        "readout_sha256":READOUT,"manifest_sha256":digest(manifest.read_bytes()),
        "corrected_reciprocal_certificate_sha256":digest(cert_path.read_bytes()),
        "repaired_groups":[e for _,e in sorted(selected.items())],
        "refinement_pilot_sha256":seal,"refinement_input_shards":added,
        "checked_shards":[[k,g,*v] for (k,g),v in sorted(shards.items())],
        "source_columns":77,"archived_cubic_columns":present,"fields":fields,
        "scope":"Full 77-column repaired B5 source family in the fixed post-hook X5 calculation."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("reciprocal_certificate",type=Path)
    p.add_argument("corrected_shards",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--extra-cubic",type=Path,nargs="*",default=[])
    p.add_argument("--refinement-pilot",type=Path)
    p.add_argument("--refinement",type=Path,nargs="*",default=[])
    a=p.parse_args()
    data=check(a.archive.resolve(),a.reciprocal_certificate,a.corrected_shards.resolve(),
               [p.resolve() for p in a.extra_cubic],a.refinement,a.refinement_pilot)
    with a.output.open("x") as f:
        json.dump(data,f,separators=(",",":"))
        f.write("\n")
