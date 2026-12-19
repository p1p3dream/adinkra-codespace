#!/usr/bin/env python3
"""Finish only T(c) using an exact boost-cut reduction on its low right weights."""
from argparse import ArgumentParser
from collections import defaultdict
from math import prod
from pathlib import Path
from time import monotonic
import json
import resource
import traceback

import numpy as np

from p05_full32_metric_d9_single_transverse75 import (
    A,B,N,P,Q,ERRORS,inputs,old,fixed,Compressed,PIVOT,SLOPE,Y,C0,ENTRY,U75,left_transpose)
from p05_full32_metric_b8_traceless_shapovalov import projection_form


def transport_right(f,plan,rv,packets,limit):
    """Use full 5-slots above the boost cut, polar contraction below it."""
    root=Q.B.ROOTS
    spin=lambda s: [f.geo['weyl_spin'][i] for i in s]
    def spin_dual(s):
        m=spin(s)
        j,alpha=f.F.Rdual((*sorted(x for x,d in m[:3]),m[3][0]))
        return j,alpha*prod(d for i,d in m)%P
    def literal(q):
        h=B.S.weyl(f,{(*t,p):c*x%P for t,c in q.items() for p,x in f.polar.items()})
        z={}
        for s,n in h.items():
            p,x=f._rduals(s)
            Q.B.push(z,p,n*x)
        return z
    probe=next(iter(packets[0][3]))
    j,d=spin_dual(probe)
    assert d
    vv=literal({probe:1})
    assert all(v[:4]==j for v in vv)
    clip={v[4]:x*pow(d,-1,P)%P for v,x in vv.items()}
    assert clip
    vec_checks=spin_checks=0
    for r in list(root)[1:]:
        z=f.vec_terms[-r]
        for m in z:
            assert not sum(t*clip.get(p,0) for p,t in m.items())%P, ('polar transverse',r,m,clip)
            vec_checks+=1
        for i,m in enumerate(f.spin_terms[-r]):
            assert all((i>=16)==(j>=16) for j,t in m if t%P), ('spin bands',r,i,m)
            spin_checks+=1
    by=defaultdict(dict)
    check=0
    low_spin_only=True
    for k,(_,_,w,q,_,_) in enumerate(packets):
        if w not in plan.targets:
            continue
        sq={}
        for s,c in q.items():
            j,d=spin_dual(s)
            Q.B.push(sq,j,c*d)
        exact=literal(q)
        assert exact=={(*s,p):d*x%P for s,d in sq.items() for p,x in clip.items()}
        if w%32==4:
            low_spin_only &= all(min(s)>=16 for s in sq)
            by[w][k]=(sq,exact)
        else:
            by[w][k]=(None,exact)
        check+=1
    needed={n for w in by for n in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    # The full-quadric packets also have later boost-two descendants.
    # Only clip when all remaining edges are transverse and all their
    # requested weights remain in the compactible boost-four suffix.
    closed={}
    for j in sorted(needed,reverse=True):
        w=plan.path[j][0]
        closed[j]=(w%32==4 and all(plan.path[i][2]!=0 and closed[i] for i in child[j]))
    moves=peak=cuts=0
    values=defaultdict(dict)
    def charge(x,j):
        nonlocal moves
        moves+=x
        if moves>limit:raise RuntimeError(('clipped right move cap',moves,limit,j))
    def visit(j,v,held,low):
        nonlocal peak,cuts
        w=plan.path[j][0]
        assert not low or closed[j]
        held+=len(v)
        peak=max(peak,held)
        if held>2_000_000:raise RuntimeError(('clipped right live cap',peak,j))
        for k,qq in by.get(w,{}).items():
            q=qq[0] if low else qq[1]
            t=sum(a*v.get(s,0) for s,a in q.items())%P
            if t:values[k][j]=t
        for i in child[j]:
            w1,_,j0=plan.path[i]
            rt=-root[j0];out={}
            for a,c in v.items():
                terms=Q.B.B.sym_act(a,f.spin_terms[rt]) if low else f.act(a,rt)
                charge(len(terms),i)
                for s,z in terms.items():Q.B.push(out,s,c*z)
            if not low and closed[i]:
                dst={}
                for s,x in out.items():
                    charge(1,i)
                    if not low_spin_only or min(s[:4])>=16:Q.B.push(dst,s[:4],x*clip.get(s[4],0))
                cuts+=1
                out=dst
            if low:assert j0!=0 and closed[i]
            if out:visit(i,out,held,closed[i])
    norm=projection_form(f,rv,B.S.weyl(f,rv))
    ni=pow(norm,-1,P)
    for j in child[-1]:visit(j,rv,0,False)
    result=defaultdict(dict)
    for w,q in by.items():
        b=plan.nodes[w]
        ids=list(q)
        Y=np.array([[values[k].get(j,0)*ni%P for k in ids] for j in b],dtype=np.int64)
        ans=plan.solve_packets(w,Y)
        for j,row in zip(b,ans):
            for k,v in zip(ids,row):
                if v:result[j][k]=int(v)
    return result,dict(moves=moves,peak=peak,cuts=cuts,paths=len(needed),norm_inverse=ni,
                       polar_dual=sorted(clip.items()),vec_invariance_checks=vec_checks,
                       spin_band_checks=spin_checks,packet_dual_checks=check,low_spin_only=low_spin_only,
                       clipped_suffix_nodes=sum(closed.values()),full_nodes=len(closed)-sum(closed.values()))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('first',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    before=A.load(a.first)
    assert 'initial_Tc_blocker' in before and 'T_of_31111' not in before
    assert not before.get('full_76')
    time=monotonic()
    f0,_=old()
    _,_,pre=fixed()
    W=np.asarray(f0['reduced_functionals'],dtype=np.int64)[[1,3]]
    use=np.flatnonzero(np.any(W,axis=0))
    w,_=inputs()
    obj=Compressed([w[42+j] for j in use],W[:,use],(-SLOPE,1),lambda _:None)
    out=dict(schema='p05-d9-transverse75-boost-cut-v1',first=N.W.digest(a.first),
             compressed_input_hash=pre['compressed_packet_digest'],no_other_crosses_evaluated=True,
             no_unchanged_contraction_retry=True,prime=P,before_unit=U75)
    def save():
        out.update(seconds=monotonic()-time,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    save()
    try:
        f,le,ri,n,(pk,rec),_=obj.prep(PIVOT)
        assert pre['compressed_packet_digest']==rec['compression']['compressed_packet_digest']
        plan=Q.FactoredPlan(f,tuple(map(int,PIVOT[1])),{a[2] for a in pk})
        rhs,r=transport_right(f,plan,ri[0],pk,Q.CAP-rec['pre_moves'])
        assert r['norm_inverse']==52642
        out.update(preparation=rec,right=r)
        save()
        if not r['cuts']:
            raise RuntimeError(('no certified terminal transverse cut; unchanged exterior stage parked',r['paths']))
        v,l=left_transpose(f,plan,[le[0]],pk,rhs,Q.CAP-rec['pre_moves']-r['moves'])
    except ERRORS as exc:
        out['blocker']=repr(exc)
        out['failure_trace']=traceback.format_exc()
        save()
        print(out['blocker'],flush=True)
        return
    assert rec['pre_moves']+r['moves']+l['moves']<=Q.CAP
    c=v[0]
    target=(Y-C0*c)%P
    out.update(T_of_31111=c,left=l,total_moves=rec['pre_moves']+r['moves']+l['moves'],
               abstract_gram_work=plan.work,remaining_modular_target=target,available_columns=[])
    for q in before['attempts']:
        if 'T' not in q or 'q72' not in q:continue
        t,u=q['T']['corrected'],q['q72']['corrected']
        z=(t-u*c*pow(ENTRY,-1,P))%P
        out['available_columns'].append(dict(id=q['id'],T=t,q72=u,L=z))
        if z and 'unit76' not in out:
            out.update(unit76=U75*z%P,pivot=q['id'],projected_pivot=z,
                       this_modular_coefficient=target*pow(z,-1,P)%P,certified_rows=list(range(76)))
    save()
    print('T(c)',c,'target',target,'unit76',out.get('unit76'),flush=True)


if __name__=='__main__':
    main()
