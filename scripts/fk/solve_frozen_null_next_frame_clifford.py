#!/usr/bin/env python3
"""Exact Clifford compatibility for the next boosted frozen frame block."""

import argparse
from collections import defaultdict
from itertools import combinations_with_replacement
import json
from pathlib import Path

from probe_frozen_null_next_frame_hook import isolate_scale,load_rows
from solve_descendant_prolongations import Q, add, axpy, echelon, kernel_maps
from verify_descendant_prolongation_certificate import sha


def decompose_raw(root):
    files, labels, hooks, metrics = load_rows(root)
    gamma = json.loads(files["gamma"].read_bytes())["gamma_columns"]
    metric=json.loads(files["metric"].read_bytes())
    hx = [s ^ gamma[v][0][0] for v,s,_,_ in labels]
    n = len(hx)
    assert n==144 and set(hx)==set(range(16,32))
    metrics=isolate_scale(metrics,metric["h_component_labels"],16*n)
    cell = lambda d,j: d*n+j
    rows = defaultdict(list)
    scale = []
    for k,r in enumerate(hooks+metrics):
        if not r:
            continue
        if 16*n in r:
            assert len(r)==1
            scale.append(k)
            continue
        tag = {c//n ^ hx[c%n] for c in r}
        assert len(tag)==1
        rows[tag.pop()].append((k,r))
    assert scale and any(hooks and k>=len(hooks) for k in scale)
    maps = [{} for _ in range(16*n)]
    free = []
    raw_details = []
    for tag in range(16,32):
        slots = [cell(tag^tag_h,j) for j,tag_h in enumerate(hx)]
        index = {c:i for i,c in enumerate(slots)}
        original = [{index[c]:v for c,v in r.items()} for _,r in rows[tag]]
        p = echelon(original)
        f,k = kernel_maps(p,n)
        offset=len(free)
        names={j:offset+i for i,j in enumerate(f)}
        free += [slots[j] for j in f]
        for j,r in enumerate(k):
            maps[slots[j]] = {names[l]:v for l,v in r.items()}
        for r in original:
            z={}
            for j,x in r.items():
                axpy(z,maps[slots[j]],x)
            assert not z
        raw_details.append({"tag":tag,"rows":len(original),"rank":len(p),"free":len(f)})
    assert len(free)==240
    assert sum(a["rank"] for a in raw_details)+1==2065
    ky = [key//n ^ hx[key%n] for key in free]
    return files,hx,ky,maps,raw_details,scale,labels


def first_prolongation(hx,ky,maps):
    n=len(hx)
    nv=len(ky)
    data={}
    for tag in range(16,32):
        frame=[i for i,t in enumerate(hx) if t==tag]
        hslot={j:nv+i for i,j in enumerate(frame)}
        equations=[]
        labels=[]
        for a,b in combinations_with_replacement(range(16),2):
            for j,t in enumerate(hx):
                if a^b^t != tag:
                    continue
                r={}
                for d,e in ((a,b),(b,a)):
                    for c,v in maps[e*n+j].items():
                        assert d^ky[c]==tag
                        add(r,c,v)
                if a==b:
                    # Normalize the field variable as i H, not H.
                    add(r,hslot[j],-2)
                if r:
                    equations.append(r)
                    labels.append((a,b,j))
        assert len(frame)==9
        data[tag]=(equations,frame,labels)
    return data


def solve_block(tag, rows, frame, nv):
    piv=echelon(rows)
    n=nv+len(frame)
    f,m=kernel_maps(piv,n)
    for rr in rows:
        z={}
        for j,x in rr.items():
            axpy(z,m[j],x)
        assert not z
    projected=len(echelon(m[nv:]))
    summary = {"tag":tag,"rows":len(rows),"auxiliary_columns":nv,
            "auxiliary_rank":sum(j<nv for j in piv),
            "joint_rank":len(piv),"projected_frame_dimension":projected,
            "frame_map":[[[k,v.numerator,v.denominator] for k,v in sorted(r.items())]
                         for r in m[nv:]]}
    return summary,f,m


def second_prolongation(hx,ky,maps,first_maps):
    n0=len(hx)
    n1=len(ky)
    controls=[]
    ls={}
    ns={}
    for tag,(frame,free,m) in first_maps.items():
        # The first projection leaves H arbitrary, so all H coordinates
        # are free and only its original pivot-normalized columns occur.
        assert free[-len(frame):]==list(range(n1,n1+len(frame)))
        fmap={k:len(controls)+j for j,k in enumerate(free[:-len(frame)])}
        controls.extend((tag,k) for k in free[:-len(frame)])
        for c in range(n1):
            a=tag^ky[c]
            ns[a,c]={fmap[k]:v for k,v in m[c].items() if k<n1}
            ls[a,c]={frame[k-n1]:v for k,v in m[c].items() if k>=n1}
    t2={}
    for tag in range(16,32):
        targets=[c for c,t in enumerate(ky) if t==tag]
        uslot={c:len(controls)+i for i,c in enumerate(targets)}
        equations=[]
        for a,b in combinations_with_replacement(range(16),2):
            for c,t in enumerate(ky):
                if a^b^t != tag:
                    continue
                r={}
                for d,e in ((a,b),(b,a)):
                    for u,v in ns[d,c].items():
                        assert controls[u][0]^e==tag
                        add(r,u,v)
                    for j,v in ls[d,c].items():
                        for k,z in maps[e*n0+j].items():
                            add(r,uslot[k],v*z)
                if a==b:
                    add(r,uslot[c],-2)
                if r:
                    equations.append(r)
        t2[tag]=(equations,targets,len(controls))
    return t2


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--second",action="store_true")
    args=p.parse_args()
    files,hx,ky,maps,raw,scale,_=decompose_raw(args.results)
    first=first_prolongation(hx,ky,maps)
    output={"schema":"11d-frozen-null-next-frame-clifford-first-prolongation-v2",
            "input_sha256":{k:sha(f) for k,f in files.items()},
            "raw_blocks":raw,"scale_zero_from_literal_metric":True,
            "scale_isolating_rows":scale,
            "first_clifford_blocks":[]}
    first_maps={}
    for tag,(rows,frame,_) in first.items():
        result,free,m=solve_block(tag,rows,frame,len(ky))
        first_maps[tag]=(frame,free,m)
        output["first_clifford_blocks"].append(result)
        print({k:v for k,v in result.items() if k!="frame_map"},flush=True)
    output["projected_frame_dimension"]=sum(
        r["projected_frame_dimension"] for r in output["first_clifford_blocks"])
    output["scope"]="Fixed null, radical reduced, next boosted source block, with literal metric and hooks zero; values of a common field in any module over this active derivative algebra."
    args.output.write_text(json.dumps(output,indent=2)+"\n")
    print({"projected_frame_dimension":output["projected_frame_dimension"]},flush=True)
    if args.second:
        if any(free[-len(frame):]!=list(range(len(ky),len(ky)+len(frame)))
               for frame,free,_ in first_maps.values()):
            output["second_prolongation_skipped"] = (
                "The first projection already restricts the frame. "
                "Use the independent complete Fock solve for this metric convention."
            )
            args.output.write_text(json.dumps(output,indent=2)+"\n")
            return
        second=second_prolongation(hx,ky,maps,first_maps)
        output["second_clifford_blocks"]=[]
        for tag,(rows,targets,nv) in second.items():
            summary,_,_=solve_block(tag,rows,targets,nv)
            summary["projected_first_register_dimension"]=summary.pop("projected_frame_dimension")
            summary["register_map"]=summary.pop("frame_map")
            output["second_clifford_blocks"].append(summary)
            print({k:v for k,v in summary.items() if k!="register_map"},flush=True)
            args.output.write_text(json.dumps(output,indent=2)+"\n")
        output["projected_first_register_dimension"]=sum(
            r["projected_first_register_dimension"] for r in output["second_clifford_blocks"])
        args.output.write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    main()
