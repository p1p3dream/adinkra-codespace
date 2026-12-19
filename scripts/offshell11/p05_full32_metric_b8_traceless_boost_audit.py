#!/usr/bin/env python3
"""One literal nonextremal word check, not a replay of any chart column."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json

import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_scalar_seal import digest
from p05_full32_metric_b8_traceless_shapovalov import (
    Plan, read_highs, weyl, projection_form, unpack,
)

P=B.P


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--run",type=Path,required=True)
    ap.add_argument("--highest",type=Path,required=True)
    x=ap.parse_args()
    run=json.loads(x.run.read_bytes())
    chart=B.D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert run["bind"][chart.name]==digest(chart)
    f=B.Frame()
    cert=next(y for y in run["blocks"] if y["weight"]=="31110")
    H=(3,1,1,1,0)
    _,raw=read_highs(x.highest,H,f,cert["highest"])
    r,chg=B.orthogonal_highs(f,raw)
    assert chg==cert["right_copy_normalization"]
    labels=json.loads(chart.read_bytes())["chart_rows"]
    vs=sorted({v for x in labels for v,_ in B.decompose_label(x)[1]})
    qw=defaultdict(dict)
    for v in vs:
        arg=defaultdict(dict)
        for k,c in f.arg(v).items():
            w=sum(B.WW[t] for t in k[:4])+f.geo["vweights"][k[4]]
            B.push(arg[w],k,c)
        for w,q in arg.items():qw[w][v]=q
    pl=Plan(f,H,set(qw))
    assert json.loads(json.dumps(pl.stats()))==cert["plan"]
    moves=0
    def act(r,g,small):
        nonlocal moves
        a={}
        for k,c in r.items():
            z=B.B.sym_act(k,f.spin_terms[g]) if small else f.act(k,g)
            moves+=len(z)
            if moves>400_000:raise RuntimeError("single right audit work cap")
            for t,d in z.items():B.push(a,t,d*c)
        return a
    def cut(a):
        u={}
        for k,c in a.items():
            if min(k[:4])>=16 and f.geo["vweights"][k[4]]%32==0:
                i,d=f.geo["vd"][k[4]]
                B.push(u,k[:4],c*d*f.polar.get(i,0))
        return u
    def word(j):
        a=[]
        while pl.path[j][1]>=0:
            a.append(pl.path[j][2]);j=pl.path[j][1]
        return tuple(reversed(a))
    candidates=sorted((len(word(i)),i,w) for w in pl.targets for i in pl.nodes[w])
    candidates=[(n,i,w) for n,i,w in candidates if word(i)[-1]!=0]
    for _,i,w in candidates[:24]:
        gs=word(i);assert gs.count(0)==1
        full=r[1];clipped=None;cross=None
        for j in gs:
            root=-B.ROOTS[j]
            full=act(full,root,False)
            if j==0:clipped=cut(full);cross=(len(full),len(clipped))
            elif clipped is not None:clipped=act(clipped,root,True)
        checks={}
        for v,q in sorted(qw[w].items()):
            v0=projection_form(f,weyl(f,q),full)
            uu={}
            for k,c in f.F.Ra(v).items():
                if sum(B.WW[j] for j in k)==w:
                    g=[f.geo["weyl_spin"][a] for a in k]
                    z=(*sorted(y for y,d in g[:3]),g[3][0])
                    for _,d in g:c=c*d%P
                    B.push(uu,z,c)
            v1=0
            for k,c in uu.items():
                t,d=f.F.Rdual(k)
                v1+=c*d*clipped.get(t,0)
            assert v0==v1%P
            checks[int(v)]=v0
        if any(checks.values()):
            out=dict(run_sha256=digest(x.run),weight=unpack(w),right_copy=1,word=gs,
                     supports_at_crossing=cross,checked_right_values=checks,literal_moves=moves,
                     full_norm=projection_form(f,r[1],weyl(f,r[1])),
                     scope="One nonzero internal right matrix coefficient for the nonextremal cut; no chart column evaluated.")
            print(json.dumps(out,indent=2));return
    raise RuntimeError("bounded word audit found no nonzero coefficient")


if __name__=="__main__":
    main()
