#!/usr/bin/env python3
"""Cost the saved 42000 right pairing without reentering the capped transpose."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path
from tarfile import open as taropen
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,WeylFrame,weyl,projection_form,inputs,load,inventory,INVENTORY,
    fold,compress,graph,make_seeds,Budget)

FROZEN=DOC/'p05_full32_metric_d9_genuine_panel83_weyl_finish-20261203'
KEY=(4,2,0,0,0)


def archive(s):
    return FROZEN.with_name(FROZEN.name+s)


def native(f,q):
    a=archive('-binding.tgz')
    assert N.W.digest(a)==q['binding_sha256']
    with taropen(a) as t:
        src,dst=(t.extractfile(f'42000/R-highest.{s}').read() for s in ('in','out'))
    r=q['right_highest']
    assert sha256(src).hexdigest()==r['input_sha256'] and sha256(dst).hexdigest()==r['output_sha256']
    head,_,*rows=dst.splitlines()
    n,nrows,rk,*_,det=map(int,head.split())
    assert (n,nrows,rk,det)==(1656,3500,1654,28561)
    kk=f.basis(B8.ew(tuple(2*a for a in KEY)))
    vv=[]
    for row in rows:
        p,*v=map(int,row.split())
        assert v[p]==1
        vv.append({k:a for k,a in zip(kk,v,strict=True) if a})
    u,nn=B8.orthogonal_highs(f,vv)
    assert nn==q['normalization']
    assert [projection_form(f,v,weyl(f,v)) for v in u]==q['norms']
    return u


def dual_coefficient(f,r,old,new):
    # Independently transpose because the sorted monomial act in the
    # first three slots has the precursor's (not the target's) count.
    a=old[:3];x,z=new[:3],new[3:]
    n=0
    if old[3:]==z:
        for t,c in Counter(a).items():
            for u,v in f.spin_terms[r][t]:
                k=list(a);k[k.index(t)]=u
                if tuple(sorted(k))==x:n+=c*v
    if a==x and old[4]==new[4]:
        n+=sum(v for k,v in f.spin_terms[r][old[3]] if k==new[3])
    if old[:4]==new[:4]:
        n+=f.vec_terms[r][old[4]].get(new[4],0)
    return n%P


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    start=monotonic()
    q=A.load(FROZEN.with_suffix('.json'))
    assert N.W.digest(FROZEN.with_suffix('.json'))=='412d09121b7422f0e1f993dcf243822ba1b9952a52a5e0a6133eb6678faeca21'
    dots=archive('-dots.json');assert N.W.digest(dots)==q['axis']['literal_dot_table']
    v={(j,p):a for j,p,a in A.load(dots)}
    assert len(v)==4504
    met=q['axis']['meter']
    assert q['axis']['charged']-met['right_predecessor_root_tests']-met['right_transpose_transitions']==14891505
    old=14891505
    c=Budget(old)
    out=dict(schema='p05-d9-42000-final-scalar-preflight-v1',prior=N.W.digest(FROZEN.with_suffix('.json')),
             left_dots=N.W.digest(dots),prior_charge=old,cap=Q.CAP,remaining=Q.CAP-old,
             no_old_left_descent_or_transpose=True,frame='42000',probe_copy=0)
    def save():
        out.update(used=c.used,additional=c.note(),seconds=monotonic()-start,
                   rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');tmp.replace(x.out)
    save()
    f=WeylFrame()
    inv=next(i for i in inventory() if tuple(i['highest_weight'])==KEY)
    assert json.loads(json.dumps(inv))==next(i for i in A.load(INVENTORY)['inventory'] if tuple(i['highest_weight'])==KEY)
    assert inv['right_multiplicity']==2 and inv['left_multiplicity']==1
    assert q['cubic_trace_unit']['determinant']==33042
    out['exact_inventory']=dict(entry=inv,archive=N.W.digest(INVENTORY),gamma_trace_unit=33042,
                               right_highest=q['right_highest'],normalization=q['normalization'])
    h=native(f,q)
    word,_=inputs()
    w=[word[j] for j in range(42,84)]
    k=np.array(q['functional'],dtype=np.int64)
    _,_,_,W,rr,_,_,_,K,_=load()
    assert not (k@K%P).any()
    assert (rr[2]-np.asarray(q['elimination_coefficients'])@rr[:2])%P==34630
    pp=Q.packets(f,True,w)+Q.packets(f,False,w)
    z,s=compress(fold(pp,k,0),KEY,emit=True,nrows=1,work_cap=Q.CAP)
    assert z['compressed_packet_digest']==q['axis']['packet_sha256']
    assert sum(z['arithmetic_work'])==q['axis']['preparation']
    pk=[(0,w,w,dict(y),dict(e[0]),()) for w,y,e in s]
    plan=Q.FactoredPlan(f,KEY,{u[2] for u in pk})
    bands,_,_=graph(plan,pk)
    B.S.weyl=weyl
    # Rehydrate and hash the charged recipe; it is not a new work allowance.
    seed,pr=make_seeds(f,plan,bands,v,pk,met['right_seed_assembly'])
    assert pr['moves']==met['right_seed_assembly']
    sr=x.out.with_name(x.out.stem+'-seed.json.gz')
    payload=dict(packets=z['compressed_packet_digest'],path=plan.path,
                 seeds=[(j,sorted(v.items())) for j,v in sorted(seed.items())])
    sr.write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
    out.update(seed_recipe=dict(work=pr,sha256=N.W.digest(sr),compressed_packets=z['compressed_packet_digest']),
               reconstructed_prior_work_not_recounted=True)
    kids=defaultdict(list)
    needed=set()
    depths={}
    nearest={}
    for j in seed:
        k=j;d=0
        while k>=0:
            nearest[k]=min(d,nearest.get(k,d))
            needed.add(k)
            k=plan.path[k][1];d+=1
    for j in sorted(needed):
        p0=plan.path[j][1]
        kids[p0].append(j)
        depths[j]=depths.get(p0,-1)+1
    for p0 in kids:kids[p0].sort(key=lambda j:(nearest[j],j))
    counts=dict(completed_edges=0,proved_zero_edges=0,complete_nodes=0,
                complete_seed_nodes=0,deepest_completed=0,peak_live=0,sum_so_far=0)
    out.update(forward_graph=dict(kept_nodes=len(needed),seed_nodes=len(seed),root_depth_to_first=nearest[kids[-1][0]],
                                  only_seed_ancestor_closure=True,
                                  terminal_slot_test='intersection with actual nonzero seed keys'),
               forward=counts)
    save()
    best={}
    def go(j,u,held=0):
        held+=len(u)
        counts['peak_live']=max(counts['peak_live'],held)
        assert held<=2_000_000
        counts['complete_nodes']+=1
        counts['deepest_completed']=max(counts['deepest_completed'],depths[j])
        if j in seed:
            v=seed[j]
            a,b=(u,v) if len(u)<len(v) else (v,u)
            c.meter('saved_seed_intersection_pairing',len(a))
            s0=sum(x*b.get(k,0) for k,x in a.items())%P
            if s0 and 'nonzero_seed_pairing' not in out:
                hit=next(k for k in a if k in b)
                out['nonzero_seed_pairing']=dict(node=j,depth=depths[j],value=s0,witness_key=hit,
                                                   forward=u[hit],dual=v[hit],product=u[hit]*v[hit]%P)
            counts['sum_so_far']=(counts['sum_so_far']+s0)%P
            counts['complete_seed_nodes']+=1
        for k in kids.get(j,[]):
            r=-Q.B.ROOTS[plan.path[k][2]]
            out['current_edge']=[j,k,int(r)]
            y={}
            direct=seed.get(k) if not kids.get(k) else None
            for a,b in u.items():
                ar=f.act(a,r)
                c.meter('literal_forward_transition_tests',len(ar))
                for d,z in ar.items():
                    if direct is not None and d not in direct:continue
                    if not best or (direct is not None and not best.get('actual_seed')):
                        zz=dual_coefficient(f,r,a,d)
                        assert zz==z%P
                        tgt=direct[d] if direct is not None else 1
                        value=b*zz*tgt%P
                        assert value
                        best.update(parent=j,child=k,root=int(r),old=a,new=d,forward=b,
                                    transposed_coeff=zz,dual=tgt,pairing=value,actual_seed=direct is not None)
                    Q.B.push(y,d,z*b)
            counts['completed_edges']+=1
            if not y:counts['proved_zero_edges']+=1
            else:go(k,y,held)
    try:
        for j in kids[-1]:go(j,h[0])
        out['value']=counts['sum_so_far']*pow(q['norms'][0],-1,P)%P
        if out['value']:
            a=out['value'];c0=34630*pow(a,-1,P)%P
            assert a*c0%P==34630
            out.update(minor=62750*a%P,coefficient=c0)
    except RuntimeError as e:
        out['blocked']=repr(e)
    if best:out['local_signed_check']=best
    save()


if __name__=='__main__':
    main()
