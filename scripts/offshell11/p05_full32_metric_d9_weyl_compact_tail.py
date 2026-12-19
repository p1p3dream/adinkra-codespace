#!/usr/bin/env python3
"""Weyl right descent with the curvature contraction at any compact-only tail."""
from collections import defaultdict
from math import prod
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import P,Q,weyl,projection_form


def compact_tail_right(f,plan,rv,packets,limit):
    B=Q.B
    nu=projection_form(f,rv,weyl(f,rv))
    assert nu
    by=defaultdict(dict)
    controls={}
    cov={k:int(c)*int(f.polar.get(j,0))%P for k,(j,c) in enumerate(f.geo['vd']) if j in f.polar}
    assert cov and all(cov.values())
    # The computed functional, not just the polarization vector, must be
    # invariant for every compact generator used after a cut.
    for i,r in enumerate(B.ROOTS):
        if i:
            for s in (r,-r):
                assert all(not sum(v*cov.get(k,0) for k,v in a.items())%P for a in f.vec_terms[s])
    # Bind contraction signs/factors to the uncut literal projection on a
    # scalar spinor test.  A unit spin pairing isolates every tensor slot.
    g=f.geo
    sig=(16,16,16,16)
    pi=[g['weyl_spin'][i] for i in sig]
    w=(*sorted(i for i,_ in pi[:3]),pi[3][0])
    k,c=f.F.Rdual(w)
    a=c*prod(x for _,x in pi)%P
    assert a
    w0=weyl(f,{(*sig,j):c for j,c in f.polar.items()})
    for j in range(len(g['vd'])):
        assert projection_form(f,w0,{(*k,j):1})==a*cov.get(j,0)%P
    for i,(_,_,w,q,_,_) in enumerate(packets):
        if w not in plan.targets:continue
        d={}
        for t,c in q.items():
            u=[g['weyl_spin'][i] for i in t]
            k=(*sorted(i for i,_ in u[:3]),u[3][0])
            k,c0=f.F.Rdual(k)
            B.push(d,k,c*c0*prod(x for _,x in u))
        by[w][i]=d
    needed={n for w in by for n in plan.nodes[w]}
    for j in list(needed):
        k=j
        while plan.path[k][1]>=0:
            k=plan.path[k][1]
            needed.add(k)
    child=defaultdict(list)
    full=set()
    for j in sorted(needed,reverse=True):
        _,p0,n=plan.path[j]
        child[p0].append(j)
        if p0>=0 and (n==0 or j in full):full.add(p0)
    for i in child:child[i].sort()
    moves=peak=0
    cuts=defaultdict(int)
    steps=defaultdict(int)
    vals=defaultdict(dict)
    def charge(tag,q):
        nonlocal moves
        moves+=q;steps[tag]+=q
        if moves>limit:raise RuntimeError(('Weyl compact-tail forward cap',moves,limit,tag))
    def cut(u):
        d={}
        charge('curvature_slot_contraction',len(u))
        for k,c in u.items():
            if k[4] in cov:B.push(d,k[:4],c*cov[k[4]])
        return d
    def visit(j,u,uncut,held):
        nonlocal peak
        assert uncut==(j in full)
        held+=len(u)
        peak=max(peak,held)
        if held>2_000_000:raise RuntimeError(('Weyl compact-tail live cap',held,j))
        w=plan.path[j][0]
        if by.get(w):
            ru=cut(u) if uncut else u
            for p,q in by[w].items():
                charge('projected_packet_dot_terms',len(q))
                a=sum(c*ru.get(k,0) for k,c in q.items())%P
                if a:
                    vals[p][j]=a
                    if uncut and not controls:
                        raw=weyl(f,{(*k,l):c*d%P for k,c in packets[p][3].items() for l,d in f.polar.items()})
                        charge('literal_projection_control',len(raw))
                        assert a==projection_form(f,raw,u)
                        controls.update(node=j,packet=p,uncut_literal=a)
        for k in child.get(j,[]):
            w0,_,n=plan.path[k]
            r=-B.ROOTS[n]
            d={}
            if not uncut:assert n!=0 and k not in full
            for a,c in u.items():
                z=f.act(a,r) if uncut else B.B.sym_act(a,f.spin_terms[r])
                charge('full_transitions' if uncut else 'compact_spin_transitions',len(z))
                for t,b in z.items():B.push(d,t,c*b)
            if uncut and k not in full:
                d=cut(d)
                cuts[w0%32]+=1
            if d:visit(k,d,k in full,held)
    for j in child[-1]:
        visit(j,rv if j in full else cut(rv),j in full,0)
    ri=pow(nu,-1,P)
    result=defaultdict(dict)
    for w,pp in by.items():
        ns=plan.nodes[w]
        a=np.asarray([[vals[p].get(j,0)*ri%P for p in pp] for j in ns],dtype=np.int64)
        b=plan.solve_packets(w,a)
        for j,c in zip(ns,b,strict=True):
            for p,d in zip(pp,c,strict=True):
                if d:result[j][p]=int(d)
    return result,dict(moves=moves,norm_inverse=ri,full_norm=nu,peak=peak,paths=len(needed),
        tensor_nodes=len(full),compact_tensor_free_nodes=len(needed)-len(full),cuts_by_boost=dict(cuts),
        literal_projection_control=controls,meter=dict(steps))
