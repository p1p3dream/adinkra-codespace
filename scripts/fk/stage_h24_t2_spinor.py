#!/usr/bin/env python3
"""GPU-ready test of the boost-five H24 v28 image at fixed literal h25."""
import argparse
from collections import Counter,defaultdict
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from random import Random
import struct

import numpy as np

from materialize_high_frame_metric_tiles import apply_metric
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import bitmask,h260,normalized_inputs,offsets,slots


def candidates(limit,anchors,met,labels,raw,sh,cs):
    rng=Random(24028)
    rng.shuffle(anchors)
    seen=set()
    found={}
    for pos in range(limit*6):
        n=len(anchors)
        w=anchors[pos%n]
        r=(pos//n)%4
        rest=rng.sample([j for j in range(16) if j not in w],4-r)
        rad=rng.sample(range(16,32),r)
        comp=tuple(sorted((*w,*rest,*rad)))
        if comp in seen:
            continue
        seen.add(comp)
        for vec in h260(comp,16,met,labels,raw,sh,cs,boost=5):
            if vec:
                found[comp,tuple(tuple(k) for k in vec)]=None
        if len(found)>=limit:
            break
    return list(found)


def slots4(complement):
    return [bitmask(x) for x in combinations((j for j in complement if j<16),4)]


def stage(root,d,o,limit):
    _,raw,met,labels,sh,cs,_=normalized_inputs(root)
    anchors=list(combinations(range(16),4))
    pk=candidates(limit,anchors,met,labels,raw,sh,cs)
    req=defaultdict(set)
    for comp,q in pk:
        m=bitmask(comp)
        w=ALL^m
        assert not apply_metric({(w,i):x for i,x in q},met,labels)
        assert all(offsets(comp)^s^sh[a]^cs==16 for i,_ in q for a,s,_ in raw[i])
        rs={32*a+s for i,_ in q for a,s,_ in raw[i]}
        for r in slots4(comp):
            req[m^r].update(rs)
    masks=sorted(req)
    requests=[[m,a] for m in masks for a in sorted(req[m])]
    lookup={tuple(k):i for i,k in enumerate(requests)}
    old=d/"H26-real-block-sample/quartic-requests.bin"
    orig=old.read_bytes()
    n0,_,*rest=struct.unpack_from("<5I",orig,8)
    staged=(orig[:8]+struct.pack("<5I",len(masks),len(requests),*rest)
            +np.asarray(masks,dtype="<u4").tobytes()
            +np.asarray([[lookup.get((m,i),-1) for i in range(352)] for m in masks],dtype="<i4").tobytes()
            +orig[28+353*4*n0:])
    o.mkdir(parents=True,exist_ok=True)
    f=o/"h24-quartics.bin"
    f.write_bytes(staged)
    meta=dict(schema="11d-boost-five-metric-null-H24-stage-v1",
              bank_input_sha256=digest(f),frozen_stencil_sha256=digest(old),
              metric_zero_packets=pk,raw_requests=requests,masks=len(masks),
              complement_radical_count_histogram=sorted(Counter(sum(j>=16 for j in c) for c,_ in pk).items()))
    (o/"stage.json").write_text(json.dumps(meta,sort_keys=True,separators=(",",":"))+"\n")
    print(f"{len(pk)} exact metric-zero H24 packets, {len(requests)} requests on {len(masks)} quartets",flush=True)


def assemble(root,o):
    _,raw,_,_,sh,cs,_=normalized_inputs(root)
    f=o/"stage.json"
    meta=json.loads(f.read_bytes())
    assert digest(o/"h24-quartics.bin")==meta["bank_input_sha256"]
    g=o/"h24-quartics.i64"
    assert digest(g)==(o/"output.sha256").read_text().split()[0]
    bank=np.fromfile(g,dtype="<i8").reshape(len(meta["raw_requests"]),11)
    xref=json.loads((o/"independent-symbol-replay.json").read_bytes())
    assert xref["different_cells"]==0 and xref["cells"]==bank.size
    look={tuple(k):i for i,k in enumerate(meta["raw_requests"])}
    keys=[(bitmask(q),a,offsets(q)^16^sh[a]) for q in combinations(range(16),4) for a in range(2,11)]
    ids={k:i for i,k in enumerate(keys)}
    m=len(ids)
    assert m==16380
    packed=[]
    vals=[]
    div=[]
    for p,(comp,io) in enumerate(meta["metric_zero_packets"]):
        mask=bitmask(comp)
        out={}
        rc=tuple((a,s,z*w) for i,w in io for a,s,z in raw[i])
        for r in slots4(comp):
            q=mask^r
            off=offsets(slots(q))^cs
            sign=(-1)**sum(j>k for k in slots(q) for j in slots(r))
            for v,s,x in rc:
                y=bank[look[q,32*v+s]]
                for a,k0 in enumerate(y):
                    if k0:
                        c=(r,a or 1,off^s^sh[v]^sh[a])
                        if a>=2:
                            add(out,ids[c],sign*x*int(k0))
                        else:
                            add(out,c,sign*x*int(k0)*(-1 if a==0 else 1))
        assert all(isinstance(k,int) for k in out)
        g=gcd(*out.values()) or 1
        div.append(g)
        for k,v in sorted(out.items()):
            packed.append(p*m+k)
            vals.append(v//g)
    loc=np.asarray(packed,dtype="<u8")
    data=np.asarray(vals,dtype="<i8")
    exact=o/"rank-matrix-exact.npz"
    np.savez_compressed(exact,indices=loc,coefficients=data,divisors=div)
    for prime in (257,509):
        c=(data%prime).astype("<u8")
        good=c!=0
        q=(loc[good]<<16)|c[good]
        (o/f"rank-{prime}.coo").write_bytes(b"FKRCOO01"+struct.pack("<Q",len(q))+q.tobytes())
    record=dict(schema="11d-literal-H24-metric-zero-v28-exact-matrix-v1",
                dimension_rows=m,columns=len(div),nnz=len(data),rank_matrix_sha256=digest(exact),
                stage_sha256=digest(f),bank_sha256=digest(o/"h24-quartics.i64"),target_rows=keys)
    (o/"matrix.json").write_text(json.dumps(record,sort_keys=True,separators=(",",":"))+"\n")
    print(f"{m} rows and {len(div)} columns, {len(data)} nonzeros",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","directory","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--packets",type=int,default=52000)
    p.add_argument("--assemble",action="store_true")
    a=p.parse_args()
    if a.assemble:
        assemble(a.root,a.out)
    else:
        stage(a.root,a.directory,a.out,a.packets)


if __name__=="__main__":
    main()
