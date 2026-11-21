#!/usr/bin/env python3
"""Exact ordinary-component chart identities, independent of the frozen source."""

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_prolongations import add, echelon
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford, wedge


PAIRS = tuple(combinations(range(11),2))
SYMM = tuple(combinations_with_replacement(range(11),2))
METRIC_INDEX = {ab:i for i,ab in enumerate(SYMM)}


def mask(items):
    return sum(1<<a for a in items)


def sym(h, a, b):
    return h.get(METRIC_INDEX[tuple(sorted((a,b)))],0)


def gradient(p, xi):
    return {i:p[a]*xi[b]+p[b]*xi[a] for i,(a,b) in enumerate(SYMM)
            if p[a]*xi[b]+p[b]*xi[a]}


def riemann(p, h):
    result={}
    for i,(a,b) in enumerate(PAIRS):
        for j,(c,d) in enumerate(PAIRS[i:],i):
            r = (
                p[a]*p[c]*sym(h,b,d) - p[b]*p[c]*sym(h,a,d)
                - p[a]*p[d]*sym(h,b,c) + p[b]*p[d]*sym(h,a,c)
            )
            if r:
                result[i,j] = r
    return result


def metric_readout(R, n):
    # I_n on both exterior pairs, with n a vector not a covector.
    out={}
    for (i,j), v in R.items():
        for u,w in ((i,j),) if i==j else ((i,j),(j,i)):
            a,b=PAIRS[u]
            c,d=PAIRS[w]
            for x,y,z in ((b,d,n[a]*n[c]),(a,d,-n[b]*n[c]),
                          (b,c,-n[a]*n[d]),(a,c,n[b]*n[d])):
                if x<=y:
                    add(out,METRIC_INDEX[x,y],z*v)
    return out


def chart(p, n, gamma):
    assert sum(x*y for x,y in zip(p,n,strict=True))==1
    h_cols=[riemann(p,{i:1}) for i in range(66)]
    for h,R in enumerate(h_cols):
        v=metric_readout(R,n)
        assert riemann(p,v)==R
        pulled = [sum(n[a]*sym({h:1},a,b) for a in range(11)) for b in range(11)]
        twice = sum(n[b]*pulled[b] for b in range(11))
        xi2 = [2*pulled[b]-p[b]*twice for b in range(11)]
        out={h:2}
        for j,x in v.items():
            add(out,j,-2*x)
        assert gradient(p,xi2)==out
    assert len(echelon(h_cols))==55
    k_cols=[gradient(p,[int(i==j) for i in range(11)]) for j in range(11)]
    assert len(echelon(k_cols))==11 and all(not riemann(p,h) for h in k_cols)

    # Contraction in form slots uses the actual dual vector n.
    eta_n=tuple(-n[0] if i==0 else n[i] for i in range(11))
    form_counts={}
    for j in range(0,5):
        forms = [{(mask(ab),0):1} for ab in combinations(range(11),j)]
        cols=[]
        for f in forms:
            curv=wedge(p,f)
            p_n=wedge(p,wedge(eta_n,f,True))
            for k,x in wedge(eta_n,curv,True).items():
                add(p_n,k,x)
            assert p_n==f and not wedge(p,curv)
            cols.append(curv)
        form_counts[j]={"rank":len(echelon(cols)),"domain_columns":len(cols)}
    assert [form_counts[j]["rank"] for j in range(5)]==[1,10,45,120,210]

    ricci=[]
    for R in h_cols:
        ric={}
        for a in range(11):
            ea=tuple(int(v==a) for v in range(11))
            for j,v in metric_readout(R,ea).items():
                add(ric,j,(-1 if a==0 else 1)*v)
        ricci.append(ric)
    a_euler = [wedge(p,wedge(p,{(mask(ab),0):1}),True)
               for ab in combinations(range(11),3)]
    w = lambda r: clifford(gamma,r,True)
    t = lambda r: clifford(gamma,r,False)
    psi_euler = []
    for a in range(11):
        for s in range(32):
            R = wedge(p,{(1<<a,s):1})
            tz = t(R)
            E = w(t(tz))
            for k,v in tz.items():
                add(E,k,-2*v)
            psi_euler.append(E)
    p2 = sum(x*x for x in p[1:])-p[0]**2
    e_ranks=[len(echelon(columns)) for columns in (ricci,a_euler,psi_euler)]
    assert e_ranks==([55,120,320] if p2 else [11,36,192])
    q_ranks=[d-k-r for d,k,r in zip((66,165,352),(11,45,32),e_ranks,strict=True)]
    assert q_ranks==([0,0,0] if p2 else [44,84,128])

    return {"p":p,"p_squared":p2,"dual_vector":n,"ordinary_curvature_ranks":[55,120,10*32],
            "ordinary_gauge_ranks":[11,45,32],"ordinary_euler_ranks":e_ranks,
            "ordinary_euler_kernel_mod_gauge":q_ranks,
            "metric_chart_identities_replayed":66,"exterior_chart_identities":form_counts}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("gamma_fixture",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    examples=[
        ((1,)+(0,)*10,(1,)+(0,)*10),
        ((1,1)+(0,)*9,(1,)+(0,)*10),
        ((1,2,-1,3)+(0,)*7,(0,0,-1)+(0,)*8),
    ]
    gamma=json.loads(a.gamma_fixture.read_bytes())["gamma_columns"]
    out={"schema":"11d-ordinary-component-curvature-chart-v2",
         "gamma_fixture_sha256":sha(a.gamma_fixture),
         "chart_checks":[chart(p,n,gamma) for p,n in examples],
         "proof_scope":"Independent component potentials and gauges. This does not lift K to the frozen geometric source."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
