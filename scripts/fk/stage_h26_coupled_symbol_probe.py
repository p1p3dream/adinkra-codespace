#!/usr/bin/env python3
"""Build literal H26 zero-metric sample packets and their compact CUDA requests."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations
import json
from operator import xor
from pathlib import Path
from random import Random
import struct

import numpy as np
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from reconstruct_high_frame_source_head import gxor
from restrict_high_frame_head_boost import project
from seal_corrected_77_vertex_parity import add,t_gamma,w_metric
from stage_frozen_frame28_top_rarita import (
    ALL,digest,exact_kernel,literal_source,raw_h_bases,scaled_add,top_jets,
)


def bitmask(xs):
    return sum(1<<i for i in xs)


def slots(m):
    return [i for i in range(32) if (m>>i)&1]


def input_paths(root):
    b=root/"physical-fk-pure-primitive-source-20261119"
    return (b/"null-clifford-section-complete-fixture.json",b/"null-metric-clifford-fixture.json",b/"strict-A3-formal-plan.bin")


def offsets(comp):
    return reduce(xor,comp,0)


def normalized_inputs(root):
    fc,fm,fp=input_paths(root)
    cl,met=(json.loads(p.read_bytes()) for p in (fc,fm))
    raw=raw_h_bases(cl)
    metric=list(exact_raw_metric_columns(cl,met))
    shapes=met["h_component_labels"]
    sh=[g[0][0] for g in cl["gamma_columns"]]
    cshift=cl["C_inverse_columns"][0][0]
    return cl,raw,metric,shapes,sh,cshift,fp.read_bytes()


def h260(comp,tau,metric,shapes,raw,sh,cshift,boost=3):
    rest=ALL^bitmask(comp)
    q=offsets(comp)
    coords=[(v-1)*32+(tau^q^cshift^sh[v]) for v in range(1,11)]
    phase=[1]*16+[-1]*16
    projected=[]
    for i in coords:
        h,_=project([(rest,i,1,1)],raw,phase,boost)
        if h:
            v={k[1]:x for k,x in h.items()}
            if v not in projected:
                projected.append(v)
    if not projected:
        return []
    rows=[]
    for v in projected:
        g={}
        for i,x in v.items():
            for (d,j),a in metric[i].items():
                if d not in comp:
                    continue
                k,l=shapes[j]
                u,w=sorted((k or 1,l or 1))
                phase=(-1)**(((rest>>(d+1)).bit_count())+(k==0)+(l==0))
                mult=2 if k!=l and u==w else 1
                add(g,(d,u,w),x*a*phase*mult)
        rows.append(g)
    _,ker=exact_kernel(rows)
    out=[]
    for w in ker:
        v={}
        for i,z in w.items():
            scaled_add(v,projected[i],z)
        den=1
        from math import lcm
        for x in v.values():
            den=lcm(den,x.denominator)
        out.append([(i,int(z*den)) for i,z in sorted(v.items())])
    return out


def candidates(rhs,attempts):
    rng=Random(26031)
    anchors=sorted({ALL^row[1] for row in rhs})
    seen=set()
    for i in range(attempts):
        anchor=slots(rng.choice(anchors)) if i%4 else []
        active=[j for j in anchor if j<16]
        radical=[j for j in anchor if j>=16]
        r=rng.randrange(len(radical),4)
        rad=radical+rng.sample([j for j in range(16,32) if j not in radical],r-len(radical))
        act=active+rng.sample([j for j in range(16) if j not in active],6-r-len(active))
        c=tuple(sorted(act+rad))
        if c not in seen:
            seen.add(c)
            yield c


def mappend(p,x):
    p.extend(np.asarray(x,dtype="<i4").tobytes())


def stage(root,directory,out,attempts,limit):
    out.mkdir(parents=True,exist_ok=True)
    targets=json.loads((directory/"uncurled-correction-targets.json").read_bytes())
    rhs=targets["real"]["v30"]
    assert not targets["real"]["h27"] and rhs
    cl,raw,met,labels,sh,cs,wire=normalized_inputs(root)
    tau,={offsets(slots(ALL^w))^sh[v]^s for _,w,v,s,_,_ in rhs}
    found=[]
    req=defaultdict(set)
    progress=Counter()
    for comp in candidates(rhs,attempts):
        r=sum(x>=16 for x in comp)
        progress[r]+=1
        ker=h260(comp,tau,met,labels,raw,sh,cs)
        for rows in ker:
            found.append((comp,rows))
            for a in combinations(comp,4):
                m=bitmask(a)
                for i,z in rows:
                    for v,s,c in raw[i]:
                        req[m].add(v*32+s)
        if len(found)>=limit:
            break
    assert found
    masks=sorted(req)
    requested=[[m,v] for m in masks for v in sorted(req[m])]
    ind={tuple(k):i for i,k in enumerate(requested)}
    gamma,ci,gc,gci,plan=literal_source(cl,wire)
    fmask=sorted({t[0] for t in plan})
    frank={m:i for i,m in enumerate(fmask)}
    km=sorted({j for _,_,k,l,_,_,c in plan for j in (k,l)})
    assert len(km)<=2048
    ki={m:i for i,m in enumerate(km)}
    offs=[0]
    pro=[]
    for m in fmask:
        for s in range(32):
            y=t_gamma(gamma,t_gamma(gamma,{(m,s):1}))
            tr=w_metric(gamma,t_gamma(gamma,y))
            z={k:-660*c for k,c in y.items()}
            scaled_add(z,tr,44)
            pro.extend((a.bit_length()-1,t,c) for (a,t),c in sorted(z.items()))
            offs.append(len(pro))
    assert len(offs)==5281
    bound=16*2*sum(abs(x[-1]) for x in plan)*max(abs(x[-1]) for x in pro)
    assert bound<2**63
    tab=bytearray(b"FKH26S01"+struct.pack("<5I",len(masks),len(requested),len(plan),len(km),len(pro)))
    tab.extend(np.asarray(masks,dtype="<u4").tobytes())
    mappend(tab,[[ind.get((m,j),-1) for j in range(352)] for m in masks])
    mappend(tab,[(frank[m],ki[k],ki[l],v,c) for m,_,k,l,v,_,c in plan])
    mappend(tab,[[sg*(i+1) for j in range(32) for i,sg in [gc(m,j)]] for m in km])
    mappend(tab,[[sg*(i+1) for j in range(32) for i,sg in [gci(m)[j]]] for m in km])
    mappend(tab,[sg*(i+1) for i,sg in ci])
    mappend(tab,sh)
    mappend(tab,offs)
    mappend(tab,pro)
    path=out/"quartic-requests.bin"
    path.write_bytes(tab)
    record=dict(schema="11d-H26-exact-zero-metric-source-packets-v1",
        targets_sha256=digest(directory/"uncurled-correction-targets.json"),
        input_sha256={p.name:digest(p) for p in input_paths(root)},quartic_requests_sha256=digest(path),
        request_count=len(requested),quadruple_count=len(masks),certified_zero_metric_directions=len(found),
        evaluated_complement_counts_by_radical_population=dict(progress),boost=3,sector=tau,
        integer_accumulator_bound=bound,requests=requested,packets=found,
        scope=("Actual first-order real block, on sampled H26 source packets with zero quotient metric. "
               "A missing direction in this sample cannot exclude the full coupled H26/scale solve."))
    (out/"requests.json").write_text(json.dumps(record,separators=(",",":"),sort_keys=True)+"\n")
    print({k:record[k] for k in ("request_count","quadruple_count","certified_zero_metric_directions",
                               "evaluated_complement_counts_by_radical_population")},flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("directory",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--attempts",type=int,default=4500)
    p.add_argument("--limit",type=int,default=2400)
    a=p.parse_args()
    stage(a.root,a.directory,a.out,a.attempts,a.limit)


if __name__=="__main__":
    main()
