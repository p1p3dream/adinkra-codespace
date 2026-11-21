#!/usr/bin/env python3
"""Stage and independently replay the exact positive-boost active head solves."""

import argparse
from itertools import combinations_with_replacement
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from probe_frozen_null_next_frame_hook import isolate_scale,load_rows
from solve_descendant_prolongations import Q, axpy
from solve_descendant_reduced_null_module import field
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_lowest_frame_hook import hook_rows
from verify_frozen_null_next_frame_fock import PRIME,read_rank,read_kernel,verify_mode


def metric_quotient(metric,labels):
    ix={tuple(q):i for i,q in enumerate(labels)}
    out=[]
    for a,b in combinations_with_replacement(range(1,11),2):
        r=dict(metric[ix[a,b]])
        if a==1 and b>1:
            axpy(r,metric[ix[0,b]],-1)
        if a==b==1:
            axpy(r,metric[ix[0,1]],-2)
            axpy(r,metric[ix[0,0]],1)
        out.append(r)
    return out


def operands(root,weight):
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    lowf=d/"null-lowest-frame-hook-20261119.json"
    p,labels,h,m=load_rows(root,frame_weight=-1 if weight==-1 else 1)
    nr=len(h)
    metric=json.loads(p["metric"].read_bytes())
    g=json.loads(p["gamma"].read_bytes())["gamma_columns"]
    if weight==3:
        low=json.loads(lowf.read_bytes())
        assert low["input_sha256"]["hook_operands"]==sha(p["hooks"])
        tags=[s for s in range(32) if s not in low["lowest_frame_basis_ordinals"]]
        h,_=hook_rows(p["hooks"],tags)
        labels=[(1,s,s,-1) for s in tags] # H^1=e_s, H^0=-e_s
        p={**p,"low":lowf}
        q=[]
    elif weight==1:
        tags=[s^g[v][0][0] for v,s,_,_ in labels]
        q=metric_quotient(m,metric["h_component_labels"])
    else:
        assert weight==-1
        tags=[s^g[v][0][0] for v,s,_,_ in labels]
        # Fix the metric gauge to a literal transverse traceless h. The
        # exact full trace sets scale=0; for H alone the full trace vanishes,
        # so a further transverse trace row is redundant once the null-plane
        # slots have been set to zero.
        hlabels=metric["h_component_labels"]
        ms=isolate_scale(m,hlabels,16*len(labels))
        q=[r if j[0]<2 else {} for j,r in zip(hlabels,ms[:-1],strict=True)]
    n=len(tags)
    tags=np.array(tags,dtype=np.int64)
    out={}
    assert len(h)==nr
    for i,r in enumerate(h+q):
        if not r:
            continue
        den=lcm(*(Q(c).denominator for c in r.values()))
        d=np.array([j//n for j in sorted(r)],dtype=np.int64)
        j=np.array([j%n for j in sorted(r)],dtype=np.int64)
        v=np.array([int(Q(r[k])*den) for k in sorted(r)],dtype=np.int64)
        t=set(tags[j]^d)
        assert len(t)==1 and d.max()<16 and den%PRIME
        out[i]=(t.pop(),d,j,v,den)
    return p,labels,tags,out,sum(bool(r) for r in q)


def stage(path,tags,rows):
    with path.open("wb") as f:
        f.write(b"FKNULF01")
        f.write(struct.pack("<III",len(tags),len(rows),PRIME))
        f.write(bytes(tags.tolist()))
        for n,(t,d,j,v,den) in sorted(rows.items(),key=lambda y:(len(y[1][1]),y[0])):
            f.write(struct.pack("<III",n,t,len(d)))
            for a,b,c in zip(d,j,v,strict=True):
                z=field(Q(int(c),den))
                assert z
                f.write(struct.pack("<BBI",a,b,z))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("results",type=Path)
    ap.add_argument("weight",type=int,choices=(-1,1,3))
    ap.add_argument("prefix",type=Path)
    ap.add_argument("--verify",action="store_true",
                    help="Reconstruct the small +3 basis. For +1 use the exact vector saturation verifier.")
    ap.add_argument("--flint",type=Path)
    a=ap.parse_args()
    if a.verify and a.weight==1:
        ap.error("the +1 kernel is certified by verify_frozen_high_radical_vector_saturation.py without modular rational reconstruction")
    p,labels,tags,rows,metric=operands(a.results,a.weight)
    root=str(a.prefix)
    wire=Path(root+".bin")
    if not a.verify:
        stage(wire,tags,rows)
        print({"weight":a.weight,"columns":len(tags)*256,"nonzero_templates":len(rows),
               "metric_quotient_templates":metric,"input_sha256":sha(wire)})
        return
    assert a.flint
    rf=Path(root+".rank")
    kf=Path(root+".rank.kernel")
    ranks=read_rank(rf,len(tags)*16)
    modes=read_kernel(kf,ranks,tags)
    blocks=[]
    basis={}
    for key,r in sorted(ranks.items()):
        block=verify_mode(key,modes[key],r,tags,rows,a.flint)
        print(block,flush=True)
        blocks.append(block)
        basis[f"{key[0]}:{key[1]}"]=[
            {"unit_free_column":f,"entries":[[j,x.numerator,x.denominator] for j,x in sorted(sol.items())]}
            for f,sol in modes[key]]
    bp=Path(root+".basis.json")
    bp.write_text(json.dumps({"frame_labels":labels,"frame_tags":tags.tolist(),"sectors":basis},
                            separators=(",",":"))+"\n")
    out={"schema":"11d-frozen-physical-high-radical-actual-head-v1",
         "external_H_boost_weight":a.weight,"columns":len(tags)*256,
         "head_mode":("transverse_tracefree_metric_plus_both_hooks" if a.weight==-1
                      else "positive_boost_curvature_quotient_and_both_hooks"),
         "literal_operand_sha256":{k:sha(v) for k,v in p.items()},
         "staged_sha256":sha(wire),"producer_rank_sha256":sha(rf),"producer_kernel_sha256":sha(kf),
         "basis_sha256":sha(bp),"metric_quotient_templates":metric,
         "blocks":blocks,"exact_kernel_dimension":sum(b["basis_size"] for b in blocks)}
    Path(root+".verified.json").write_text(json.dumps(out,indent=2)+"\n")
    print({"exact_kernel_dimension":out["exact_kernel_dimension"]})


if __name__=="__main__":
    main()
