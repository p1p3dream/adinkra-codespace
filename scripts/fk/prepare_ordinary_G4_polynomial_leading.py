#!/usr/bin/env python3
"""Independently construct the leading ordinary G4 row for the null and spacelike charts."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
from struct import unpack

from prepare_null_scale_compensation import add,gaussian,mul,render
from replay_ordinary_null_weyl_dependencies import sha


def from_text(path):
    out={}
    for line in path.read_text().splitlines():
        n,*u=map(int,line.split())
        w=tuple(u[:n]); d,*z=u[n:]
        add(out,(w,d),gaussian(z))
    return out


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("full","metric","null","output"):p.add_argument(k,type=Path)
    p.add_argument("--tables",type=Path,help="also build both full chart routes using the exact Clifford table")
    a=p.parse_args()
    full=json.loads(a.full.read_text())
    assert full["schema"]=="11d-literal-ordinary-G4-highest-primal-route-v1"
    def one(active):
        out={}
        for ordinal,m,d,z,w in full["frame_routes"]:
            if d.bit_count()==3 and all(t in active for t in m):
                assert len(m)==1
                add(out,(tuple(w),d),gaussian(z))
        for m,d,z in full["independent_scale_routes"]:
            if len(m)==1 and all(t in active for t in m):
                assert d.bit_count()==2
                for (w,x),h in from_text(a.metric).items():
                    assert x.bit_count()==1
                    if d&x:continue
                    sign=(-1)**((d>>x.bit_length()).bit_count())
                    add(out,(w,d|x),mul(h,gaussian(z)),Fraction(sign,2))
        return out
    r=one({0})
    s=one({0,1})
    old={k:v for k,v in from_text(a.null).items() if k[1].bit_count()==3}
    assert r==old==s and r
    a.output.mkdir(exist_ok=False,parents=True)
    cooked=a.output/"route-leading.txt"
    cooked.write_bytes(render(r))
    report={"schema":"11d-ordinary-scale-completed-G4-leading-polynomial-probe-v1",
            "leading_routes":len(r),"route_sha256":sha(cooked),"full_literal_source_sha256":sha(a.full),
            "metric_e10_diagonal_sha256":sha(a.metric),"ordinary_null_probe_sha256":sha(a.null),
            "chart":[1,1]+[0]*9,"p_squared":1,
            "scope":"Leading exterior 15 row. All source momenta must be transported before specialization. The outer leading readout itself is identical at p0=1,p1=0 and p0=p1=1."}
    if a.tables:
        wire=a.tables.read_bytes()
        assert wire[:8]==b"X5EXACT1"
        p,=unpack("<I",wire[8:12])
        assert p==1073741783
        words=unpack("<24576I",wire[12:12+4*24576])
        def val(n):
            z=2*n%p
            if 2*z>p:z-=p
            return Fraction(z,2)
        def bracket(active):
            return {(s,d):tuple(sum(val(words[2048+22*(32*s+d)+2*k+i]) for k in active) for i in (0,1))
                    for s in range(32) for d in range(32)}
        def left(w,d,br):
            sign=lambda u: (-1)**((w&((1<<u)-1)).bit_count())
            if not (w>>d&1):yield w|(1<<d),(sign(d),0)
            for u in range(32):
                c=br[d,u]
                if (w>>u&1) and any(c):yield w^(1<<u),tuple(sign(u)*x for x in c)
        mr=from_text(a.metric)
        def full_chart(active):
            br=bracket(active)
            assert br[0,15]==br[15,0]==(0,1) and not any(br[0,0]) and not any(br[15,15])
            ans={}
            for ordinal,m,d,z,w in full["frame_routes"]:
                if all(t in active for t in m):
                    add(ans,(tuple(w),d),gaussian(z))
            for m,d,z in full["independent_scale_routes"]:
                if not all(t in active for t in m):continue
                assert d.bit_count()==2
                k,h=[i for i in range(32) if d>>i&1]
                for (w,x),metric in mr.items():
                    c=mul(gaussian(z),metric)
                    for mid,v in left(x,h,br):
                        for word,f in left(mid,k,br):
                            add(ans,(w,word),mul(mul(c,v),f),Fraction(1,2))
                    add(ans,(w,x),mul(c,br[k,h]),Fraction(-1,2))
            return ans
        n=full_chart({0}); x=full_chart({0,1})
        assert n==from_text(a.null) and x!=n
        report["full_chart_routes"]={}
        for name,h in (("null",n),("space",x)):
            f=a.output/f"full-{name}.txt"
            f.write_bytes(render(h))
            report["full_chart_routes"][name]={"route_sha256":sha(f),"routes":len(h)}
        report["clifford_table_sha256"]=sha(a.tables)
        report["scope"]="Full degree-one and degree-three ordinary four-form readouts, including all chart brackets and the compensated scale."
    (a.output/"sealed-plan.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print("Leading G4 routes retained",len(r))


if __name__=="__main__":
    main()
