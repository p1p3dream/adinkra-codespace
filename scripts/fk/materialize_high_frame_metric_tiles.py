#!/usr/bin/env python3
"""Explicit rational h27 and h29 lifts, using small null-boost metric tiles."""
import argparse
from collections import defaultdict,Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from reconstruct_high_frame_source_head import Columns
from restrict_high_frame_head_boost import project
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest,scaled_add
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets,slots


def apply_metric(words,met,labels):
    out={}
    den=lcm(*(Q(x).denominator for x in words.values()))
    for (word,j),x in words.items():
        y=int(x*den)
        for (d,k),z in met[j].items():
            if word>>d&1:
                continue
            a,b=labels[k]
            c,e=sorted((a or 1,b or 1))
            coeff=16*z
            assert coeff.denominator==1
            add(out,(word|(1<<d),c,e),
                y*int(coeff)*(-1)**((word>>(d+1)).bit_count()+(a==0)+(b==0))
                *(2 if a!=b and c==e else 1))
    return {k:Q(z,16*den) for k,z in out.items()}


def lift(req,degree,met,labels,raw,sh,cs,boost=3,target_radical=None):
    if target_radical is None:
        target_radical=int(degree==27)
    tiles=defaultdict(dict)
    for word,a,b,z,d in req:
        m=ALL^word
        tau=offsets(slots(m))^sh[a]^sh[b]
        assert a>=2 and b>=2 and word.bit_count()==degree
        assert (m>>16).bit_count()==target_radical
        tiles[m&65535,tau][word,a,b]=Q(z,d)
    solved={}
    stats=Counter()
    for (ac,tau),target in sorted(tiles.items()):
        reducer=Columns()
        got=None
        for rad in combinations(range(16,32),target_radical+1):
            comp=ac|bitmask(rad)
            w=ALL^comp
            sh0=tau^offsets(slots(comp))^cs
            seen=set()
            for a in range(1,11):
                i=(a-1)*32+(sh0^sh[a])
                v,_=project([(w,i,1,1)],raw,[1]*16+[-1]*16,boost)
                code=tuple(sorted(v.items()))
                if not v or code in seen:
                    continue
                seen.add(code)
                col=apply_metric(v,met,labels)
                for word,p,q in col:
                    m=ALL^word
                    assert m&65535==ac and (m>>16).bit_count()==target_radical
                    assert offset_check(m,p,q,sh)==tau
                if col:
                    reducer.add(col,v)
            if set(target)<=set(reducer.piv) and (got:=reducer.solve(target)) is not None:
                break
        if got is None:
            raise ValueError(f"h{degree} tile {ac:x}/{tau}, rank {len(reducer.piv)}, "
                             f"target {len(target)} not in sampled frame-only image")
        assert apply_metric(got,met,labels)==target
        scaled_add(solved,got,1)
        stats[len(reducer.piv)]+=1
    assert apply_metric(solved,met,labels)=={(w,a,b):Q(z,d) for w,a,b,z,d in req}
    return solved,dict(sorted(stats.items()))


def offset_check(mask,a,b,sh):
    return offsets(slots(mask))^sh[a]^sh[b]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    b=a.directory/"boost-projected/uncurled-correction-targets.json"
    proof=json.loads((a.directory/"literal-first-order-existence-sealed.json").read_bytes())
    assert proof["exact_correction_rhs_sha256"]==digest(b)
    targets=json.loads(b.read_bytes())
    _,raw,met,labels,sh,cs,_=normalized_inputs(a.root)
    result=dict(schema="11d-high-frame-explicit-first-order-local-metric-tiles-v1",
                coefficient_convention="t*(real+i*imag)*H_basis/sqrt(i)",
                target_sha256=digest(b),exact_quotient_metric_replay=True)
    for degree,phase in ((27,"imag"),(29,"real")):
        name=f"h{degree}"
        req=targets[phase][name]
        assert all(x[0]==1 for x in req)
        z,stats=lift([row[1:] for row in req],degree,met,labels,raw,sh,cs)
        result[f"H{degree-1}_{phase}"]=enc(z)
        result[f"h{degree}_tile_counts_by_sampled_rank"]=stats
        print(name,len(req),"cells",len(z),"frame terms",sum(stats.values()),"tiles",flush=True)
    (a.directory/"explicit-uncoupled-metric-H26-H28.json").write_text(
        json.dumps(result,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()
