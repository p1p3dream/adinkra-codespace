#!/usr/bin/env python3
"""Prepare one right-dual S test for a whole fixed B8 multiplicity block."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

from p05_full32_metric_d9_missing_q72 import A,B,N,P,Q,ERRORS,inputs,alternative,T
from p05_full32_metric_d9_single_transverse75 import Compressed

BLOCK=(T,'31111',0,0,'full')
LIVE=2_000_000


def left_table(f,plan,e,pk,left_budget):
    # Exactly the same forward exterior descendants as compact_columns,
    # but keep the packet dots instead of contracting with one right copy.
    bands=defaultdict(list)
    for j,(_,_,w,q,d,_) in enumerate(pk):
        if w in plan.targets:
            bands[w].append(j)
    keep={n for w in bands for n in plan.nodes[w]}
    for j in list(keep):
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            keep.add(j)
    child=defaultdict(list)
    for k in sorted(keep):
        child[plan.path[k][1]].append(k)
    vals={}
    mv=dots=terms=peak=0
    def visit(j,v,held):
        nonlocal mv,dots,terms,peak
        held+=len(v)
        peak=max(held,peak)
        if held>LIVE:
            raise RuntimeError(('sector left live entries',j,held,mv))
        w=plan.path[j][0]
        for p in bands.get(w,[]):
            q=pk[p][4]
            a,b=(q,v) if len(q)<len(v) else (v,q)
            x=sum(c*b.get(k,0) for k,c in a.items())%P
            dots+=1
            terms+=len(a)
            if mv+terms>left_budget:
                raise RuntimeError(('sector left metered dot cap',j,mv,terms,left_budget))
            if x:
                vals[j,p]=x
        for k in child[j]:
            r=f.F.down[plan.path[k][2]]
            y={}
            for p,c in v.items():
                d=Q.B.B.ext_act(p,r)
                mv+=len(d)
                if mv+terms>left_budget:
                    raise RuntimeError(('sector left metered descendant cap',k,mv,terms,left_budget))
                for k0,x in d.items():
                    Q.B.push(y,k0,c*x)
            if y:
                visit(k,y,held)
    for j in child[-1]:
        visit(j,e,0)
    return bands,vals,dict(paths=len(keep),moves=mv,packet_dots=dots,dot_terms=terms,peak=peak,
                           nonzero_left_dots=len(vals),left_total_moves=mv+terms)


def make_seeds(f,plan,bands,vals,pk,limit):
    # Left multiplication by G^{-T} equals G^{-1}, since G is the
    # literal symmetric Shapovalov Gram. Then combine right coordinate
    # duals of the rank-reduced polynomial packet factors before any
    # reverse right descent is needed.
    pol={}
    for j,(_,_,w,q,_e,_) in enumerate(pk):
        if w not in plan.targets:
            continue
        arg=B.S.weyl(f,{(*a,k):c*y%P for a,c in q.items() for k,y in f.polar.items()})
        dual={}
        for a,c in arg.items():
            b,t=f._rduals(a)
            Q.B.push(dual,b,c*t)
        pol[j]=dual
    nodes={}
    moves=0
    for w,ps in sorted(bands.items()):
        slots=plan.nodes[w]
        assert np.array_equal(plan.G[w],plan.G[w].T)
        A0=np.asarray([[vals.get((j,p),0) for p in ps] for j in slots],dtype=np.int64)
        q=plan.Gi[w]
        if isinstance(q,np.ndarray):
            assert q.shape==plan.G[w].shape==(1,1)
            co=q@A0%P
        else:
            co=plan.solve_packets(w,A0)
        assert np.array_equal(plan.G[w]@co%P,A0)
        for j,s in zip(slots,co,strict=True):
            u={}
            for p,x in zip(ps,s,strict=True):
                if not x:continue
                q=pol[p];moves+=len(q)
                if moves>limit:
                    raise RuntimeError(('sector right seed assembly cap',moves,limit,j))
                for a,d in q.items():
                    Q.B.push(u,a,int(x)*d)
            if u:nodes[j]=u
    return nodes,dict(moves=moves,nonzero_nodes=len(nodes),
                      right_seed_entries=sum(map(len,nodes.values())),
                      largest_seed_entries=max(map(len,nodes.values()),default=0),
                      literal_gram_back_substitution=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('targeted',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('seed',type=Path)
    a=p.parse_args()
    assert not a.out.exists() and not a.seed.exists()
    s=A.load(a.targeted)
    assert s['all_tested_complete_zero'] and len(s['cases'])==6
    st=monotonic()
    base,audit=alternative()
    W=np.asarray(base['s_functional'],dtype=np.int64)
    use=np.flatnonzero(W)
    words,_=inputs()
    d=Compressed([words[42+j] for j in use],W[None,use],(1,),lambda k:None)
    out=dict(schema='p05-d9-sector-right-dual-preflight-v1',targeted=N.W.digest(a.targeted),
             shape=list(BLOCK[:2]),chart=base['schema'],same_alternative_unit=audit['alternate_unit_75'],
             prime=P,no_individual_candidate_reads=True,no_right_descent=True,no_S_result=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        u=a.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    save()
    try:
        f,lo,hi,n,(pk,q),_=d.prep(BLOCK)
        assert len(lo)==1 and len(hi)==7
        norm=n['copy_normalization']
        raw_diag=np.diag(np.asarray(norm['original_highest_copy_gram'],dtype=np.int64))
        assert raw_diag.all()
        out.update(compression=q,normalization=n,left_copies=len(lo),right_copies=len(hi),
                   raw_right_norm_units=raw_diag.tolist(),left_highest_nnz=len(lo[0]))
        save()
        plan=Q.FactoredPlan(f,tuple(map(int,BLOCK[1])),{r[2] for r in pk})
        bands,vals,left=left_table(f,plan,lo[0],pk,Q.CAP-q['pre_moves'])
        mv=q['pre_moves']+left['left_total_moves']
        out.update(left=left,moves_before_seeds=mv)
        save()
        seed,work=make_seeds(f,plan,bands,vals,pk,Q.CAP-mv)
        mv+=work['moves']
        assert plan.work<=Q.CAP and mv<=Q.CAP
        serial=dict(path=plan.path,dual=[(j,sorted(v.items())) for j,v in sorted(seed.items())])
        data=json.dumps(serial,separators=(',',':')).encode()
        a.seed.write_bytes(gzip.compress(data,mtime=0))
        out.update(seed=work,total_preparation_moves=mv,budget_for_future_right_dual=Q.CAP-mv,
                   abstract_gram_work=plan.work,seed_sha256=sha256(data).hexdigest(),
                   seed_compressed_sha256=N.W.digest(a.seed),right_dual_notes=(
                       'One descendant-tree transpose would evaluate all seven raw highest copies. '
                       'Literal transpose of symmetric-slot action needs predecessor multiplicity, not output multiplicity.'))
    except ERRORS as e:
        out['preflight_blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
