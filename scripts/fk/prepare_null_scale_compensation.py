#!/usr/bin/env python3
"""Generate the literal null conformal row and its induced scale four-form."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json


def gaussian(w):
    return Q(*w[0:2]),Q(*w[2:4])


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def add(rows,key,z,factor=1):
    x,y=rows.get(key,(Q(0),Q(0)))
    r,s=z
    val=(x+factor*r,y+factor*s)
    if any(val):
        rows[key]=val
    else:
        rows.pop(key,None)


def left(word, d):
    sign=lambda i: (-1)**((word&((1<<i)-1)).bit_count())
    if not word&(1<<d):
        yield word|(1<<d),(Q(sign(d)),Q(0))
    if d<16:
        t=15-d
        if word&(1<<t):
            sign_b=(1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1)[d]
            yield word^(1<<t),(Q(0),Q(sign(t)*sign_b))


def render(rows):
    lines=[]
    for (w,m),(x,y) in sorted(rows.items()):
        lines.append(" ".join(map(str,(len(w),*w,m,x.numerator,x.denominator,y.numerator,y.denominator))))
    return ("\n".join(lines)+"\n").encode()


def main():
    ap=ArgumentParser(description=__doc__)
    for k in ("metric","g4","output"):
        ap.add_argument(k,type=Path)
    a=ap.parse_args()
    h,g=map(lambda p:json.loads(p.read_bytes()),(a.metric,a.g4))
    assert h["schema"]=="11d-literal-h1010-null-conformal-coordinate-v1"
    assert h["ordinary_metric_scale_coefficient"]==-2
    assert g["schema"]=="11d-literal-ordinary-G4-highest-primal-route-v1"
    comp=[(m,gaussian(z)) for p,m,z in g["independent_scale_routes"] if not any(p)]
    assert [m for m,z in comp]==[65538,131073]
    rows=defaultdict(dict)
    for row in h["frame_routes"]:
        w=tuple(row["word"])
        d=row["D"]
        z=gaussian(row["coefficient"])
        add(rows["metric"],(w,1<<d),z)
        for m,c in comp:
            i,j=(b for b in range(32) if m&(1<<b))
            assert i<16<=j # mutual bracket zero, Weyl and ordered words agree
            for mid,u in left(1<<d,j):
                for mask,v in left(mid,i):
                    add(rows["induced-fourform"],(w,mask),mul(mul(z,c),mul(u,v)),Q(1,2))
    outputs={}
    for name, rr in rows.items():
        wire=render(rr)
        (a.output/(name+".txt")).write_bytes(wire)
        outputs[name]={"routes":len(rr),"sha256":sha256(wire).hexdigest(),"max_depth":max(map(lambda x:len(x[0]),rr))}
    receipt={
        "schema":"11d-literal-null-scale-compensation-plans-v1",
        "metric_route_sha256":sha256(a.metric.read_bytes()).hexdigest(),
        "strict_fourform_route_sha256":sha256(a.g4.read_bytes()).hexdigest(),
        "scale_at_zero_Riemann":"Psi=h1010/2",
        "scope":"The candidate has Weyl zero. Since H-only strict G4 is zero on the null cone, the induced-fourform rows are the full strict G4 after the unique Riemann-canceling scale leg.",
        "plans":outputs,
    }
    (a.output/"plan.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
