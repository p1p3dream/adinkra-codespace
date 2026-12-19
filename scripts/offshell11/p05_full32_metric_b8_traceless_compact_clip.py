#!/usr/bin/env python3
"""Exact active-sector pruning for the boost-extremal right word tape."""
from collections import defaultdict

import numpy as np

from p05_full32_metric_b8_traceless_shapovalov import (
    B,P,ROOTS,WW,projection_form,push,weyl,
)


def read_compact(plan,right,vs,limit,contract_vector=False):
    F=plan.F
    assert plan.H[0]==2
    # Compact roots preserve boosts of each spinor and of the vector pair.
    for rt in (*ROOTS[1:],*(-r for r in ROOTS[1:])):
        assert all(WW[i]%32==WW[j]%32 for j,l in enumerate(F.spin_terms[rt]) for i,c in l)
        vb=F.geo["vweights"]
        assert all(vb[i]%32==vb[j]%32 for j,l in enumerate(F.vec_terms[rt]) for i in l)
    if contract_vector:
        # Move the invariant tensor contraction to the literal highest row.
        # It intertwines every compact lowering operator.
        for rt in (*ROOTS[1:],*(-r for r in ROOTS[1:])):
            z={}
            for j,c in F.polar.items():
                for i,d in F.vec_terms[rt][j].items():push(z,i,c*d)
            assert not z
        z={}
        for j,c in F.polar.items():
            a,b=F.geo["V2"][j]
            (x,u),(y,v)=F.geo["weyl_vector"][a],F.geo["weyl_vector"][b]
            push(z,F.geo["w2n"][tuple(sorted((x,y)))],c*u*v)
        assert z==F.polar
    queries=defaultdict(dict)
    for v in vs:
        q=defaultdict(dict)
        arg=F.F.Ra(v) if contract_vector else F.arg(v)
        for k,c in arg.items():
            assert min(k[:4])>=16
            w=sum(WW[t] for t in k[:4])
            if not contract_vector:
                assert F.geo["vweights"][k[4]]%32==0
                w+=F.geo["vweights"][k[4]]
            if w in plan.targets:push(q[w],k,c)
        for w,u in q.items():
            if not contract_vector:
                queries[w][v]=weyl(F,u)
            else:
                out={}
                for k,c in u.items():
                    g=[F.geo["weyl_spin"][i] for i in k]
                    z=(*sorted(x for x,d in g[:3]),g[3][0])
                    push(out,z,c*g[0][1]*g[1][1]*g[2][1]*g[3][1])
                queries[w][v]=out
    needed={k for w in queries for k in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            assert plan.path[j][2]>0
            j=plan.path[j][1];needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    vals=defaultdict(dict);move=0;peak=0
    def dfs(j,v,live):
        nonlocal move,peak
        w,_,_=plan.path[j]
        live+=len(v)
        if live>2_000_000:raise RuntimeError(("compact clipped entries cap",plan.H,live))
        peak=max(peak,live)
        for k,q in queries.get(w,{}).items():
            if contract_vector:
                val=0
                for k,c in q.items():
                    u,d=F.F.Rdual(k)
                    val+=c*d*v.get(u,0)
                val%=P
            else:val=projection_form(F,q,v)
            if val:vals[k][j]=val
        for h in child[j]:
            rt=-ROOTS[plan.path[h][2]]
            u={}
            for k,c in v.items():
                z=B.sym_act(k,F.spin_terms[rt]) if contract_vector else F.act(k,rt)
                move+=len(z)
                if move>limit:raise RuntimeError(("compact clipped work cap",plan.H,move,h))
                for n,d in z.items():push(u,n,c*d)
            if u:dfs(h,u,live)
    norm=projection_form(F,right,weyl(F,right))
    assert norm
    clipped={k:c for k,c in right.items() if min(k[:4])>=16 and F.geo["vweights"][k[4]]%32==0}
    if contract_vector:
        u={}
        for k,c in clipped.items():
            j,d=F.geo["vd"][k[4]]
            push(u,k[:4],c*d*F.polar.get(j,0))
        clipped=u
    for j in child[-1]:
        if clipped:dfs(j,clipped,0)
    reciprocal=pow(norm,-1,P)
    rhs={}
    for v in vs:
        z={}
        for w,u in queries.items():
            if v not in u:continue
            basis=plan.nodes[w]
            a=np.array([vals[v].get(j,0) for j in basis],dtype=np.int64)
            c=plan.Gi[w]@(a*reciprocal%P)%P
            for j,x in zip(basis,c):
                if x:z[j]=int(x)
        rhs[v]=z
    return rhs,dict(literal_moves=move,peak=peak,needed_paths=len(needed),
                    raw_highest_support=len(right),clipped_highest_support=len(clipped),
                    full_highest_norm=norm,vector_contracted_at_highest=contract_vector)


def read_after_boost(plan,right,vs,limit):
    """Carry full mixed boosts until the word first reaches boost four."""
    F=plan.F
    assert plan.H[0]>2
    for rt in (*ROOTS[1:],*(-r for r in ROOTS[1:])):
        assert all(WW[i]%32==WW[j]%32 for j,l in enumerate(F.spin_terms[rt]) for i,c in l)
        vb=F.geo["vweights"]
        assert all(vb[i]%32==vb[j]%32 for j,l in enumerate(F.vec_terms[rt]) for i in l)
        z={}
        for j,c in F.polar.items():
            for i,d in F.vec_terms[rt][j].items():push(z,i,c*d)
        assert not z
    z={}
    for j,c in F.polar.items():
        a,b=F.geo["V2"][j]
        (x,u),(y,v)=F.geo["weyl_vector"][a],F.geo["weyl_vector"][b]
        push(z,F.geo["w2n"][tuple(sorted((x,y)))],c*u*v)
    assert z==F.polar
    queries=defaultdict(dict)
    for v in vs:
        q=defaultdict(dict)
        for k,c in F.F.Ra(v).items():
            w=sum(WW[t] for t in k)
            if w in plan.targets:
                g=[F.geo["weyl_spin"][i] for i in k]
                z=(*sorted(x for x,d in g[:3]),g[3][0])
                push(q[w],z,c*g[0][1]*g[1][1]*g[2][1]*g[3][1])
        for w,u in q.items():queries[w][v]=u
    needed={k for w in queries for k in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    vals=defaultdict(dict);move=0;peak=0;cuts=[]
    def dfs(j,v,live,low):
        nonlocal move,peak
        w,_,_=plan.path[j]
        assert low==(w%32==4)
        live+=len(v)
        if live>2_000_000:raise RuntimeError(("nonextremal clipped entries cap",plan.H,live))
        peak=max(peak,live)
        for k,q in queries.get(w,{}).items():
            val=0
            for a,c in q.items():
                u,d=F.F.Rdual(a)
                val+=c*d*v.get(u,0)
            if (val:=val%P):vals[k][j]=val
        for h in child[j]:
            new_boost,_,root=plan.path[h]
            rt=-ROOTS[root]
            u={}
            for k,c in v.items():
                z=B.sym_act(k,F.spin_terms[rt]) if low else F.act(k,rt)
                move+=len(z)
                if move>limit:raise RuntimeError(("nonextremal clipped work cap",plan.H,move,h))
                for n,d in z.items():push(u,n,c*d)
            if not low and new_boost%32==4:
                assert root==0
                clipped={}
                for k,c in u.items():
                    move+=1
                    if move>limit:raise RuntimeError(("nonextremal projection work cap",plan.H,move,h))
                    if min(k[:4])>=16:
                        a,d=F.geo["vd"][k[4]]
                        push(clipped,k[:4],c*d*F.polar.get(a,0))
                cuts.append((len(u),len(clipped)))
                u=clipped
            if u:dfs(h,u,live,new_boost%32==4)
    norm=projection_form(F,right,weyl(F,right))
    assert norm
    for j in child[-1]:dfs(j,right,0,False)
    reciprocal=pow(norm,-1,P)
    rhs={}
    for v in vs:
        z={}
        for w,u in queries.items():
            if v not in u:continue
            basis=plan.nodes[w]
            a=np.array([vals[v].get(j,0) for j in basis],dtype=np.int64)
            c=plan.Gi[w]@(a*reciprocal%P)%P
            for j,x in zip(basis,c):
                if x:z[j]=int(x)
        rhs[v]=z
    return rhs,dict(literal_moves=move,peak=peak,needed_paths=len(needed),full_highest_norm=norm,
                    boost4_cut_count=len(cuts),boost4_cut_sizes=cuts)
