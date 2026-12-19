#!/usr/bin/env python3
"""A costed, new q77 axis on the three raw columns of the natural 79-row carry."""
from argparse import ArgumentParser
from itertools import combinations
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_folded_panel76_q79 import (
    A,B,N,P,Q,ERRORS,inputs,FIRST,Dual,Budget,graph,build_masks,fused,literal_check,
    make_seeds,right_reverse,projection_form,compress,fold,fixed,J,weight_multiplicity)

AUD='7a84b0316429f862593b7510e21dad31f59ba393300a5e197bc2b28535954f6c'
LEDGER='c3d0c228b3c8d4bd0aae6c89bf065125759524d368d2c9bd00c19663f4a4af40'
R79=20923


def read_triple():
    d=Q.DOC/'p05_full32_metric_d9_genuine_folded_panel76_q79-20261203'
    h=d.with_suffix('.json');l=d.with_name(d.name+'-ledger.json')
    assert (N.W.digest(h),N.W.digest(l))==(AUD,LEDGER)
    return A.load(h),A.load(l)


def select(q,w,pack,h,cc):
    """Exact support-arrangement screen with a weighted packet proxy."""
    L=len(q)
    cost=np.zeros(L,dtype=np.int64)
    mult={}
    for i,_,j,l,r,_ in pack:
        cc.meter('axis_weight_packet_probes',1)
        if j not in mult:mult[j]=weight_multiplicity(h,j)
        cost[i]+=mult[j]*(len(l)+len(r))
    n=[i for i in range(L) if w[:,i].any()]
    cand={(0,0,0)}
    coeff=w.T.tolist()
    rhs=q.tolist()
    for k in (1,2,3):
        for rr in combinations(n,k):
            cc.meter('affine_intersection_cases',1)
            z=[coeff[i][:]+[-rhs[i]%P] for i in rr]
            piv=[]
            for j in range(3):
                p=next((i for i in range(len(piv),k) if z[i][j]%P),None)
                if p is None:continue
                c=len(piv);piv.append(j)
                z[c],z[p]=z[p],z[c]
                d=pow(z[c][j],-1,P)
                z[c]=[x*d%P for x in z[c]]
                for i in range(k):
                    if i!=c and z[i][j]:
                        a=z[i][j]
                        z[i]=[(x-a*y)%P for x,y in zip(z[i],z[c],strict=True)]
                if len(piv)==k:break
            if len(piv)!=k:continue
            u=[0]*3
            for i,j in enumerate(piv):u[j]=z[i][3]
            assert all((rhs[i]+sum(a*b for a,b in zip(u,coeff[i],strict=True)))%P==0 for i in rr)
            cand.add(tuple(u))
    def score(t):
        cc.meter('axis_weight_coordinate_tests',L)
        y=(q+np.asarray(t,dtype=np.int64)@w)%P
        q0=np.flatnonzero(y)
        return int(cost[q0].sum()),len(q0),sum(bool(k) for k in t),t
    ans=sorted(map(score,cand))
    return ans[0][-1],dict(costed_candidates=len(ans),plain_packet_weighted_cost=int(cost[np.flatnonzero(q)].sum()),
                    effective_weighted_cost=ans[0][0],support=ans[0][1],costs_per_coordinate=cost.tolist(),
                    best=ans[:4],cost_proxy_not_contraction_bound=True)


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    q=a.parse_args()
    assert not q.out.exists()
    tick=monotonic()
    s,raw79=read_triple()
    b,ab,c,old= fixed()
    assert s['natural_unit']==R79 and s['natural_triple_det']==62053
    assert s['certified_rows']==[*range(77),78,79]
    G=np.asarray(s['natural_rows'],dtype=np.int64)
    assert J.determinant(G,P)==62053
    assert s['modular_solution']==[54242,43700,24183]
    W=np.column_stack((-np.asarray(b['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    natural=W[[0,2,3]]
    w=W[1]
    use=np.flatnonzero(np.any(W,axis=0))
    words,_=inputs()
    lit_words=[words[42+j] for j in use]
    r=Dual(lit_words,W[:,use],lambda _:None,check_left=False).reader
    f,lo,hi,n=r.high(*FIRST[:2])
    assert sha256(json.dumps(sorted(lo[1].items()),separators=(',',':')).encode()).hexdigest()==old['fixed_seed']['literal_sparse_sha256']
    out=dict(schema='p05-d9-folded-panel76-q77-v1',parent=AUD,retained79=R79,old_norm76=57032,
             prime=P,fixed_left=1,known_natural_triple=G.tolist(),saved_coefficients=s['modular_solution'],
             natural_triple_rows=[76,78,79],q77_target_before_triple=63246,
             no_q79_or_old47_replay=True,fused_progress={})
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-tick,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   charged=cc.used,meter=cc.note())
        u=q.out.with_suffix('.tmp');u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(q.out)
    save()
    try:
        h=tuple(map(int,FIRST[1]))
        pk=Q.packets(f,True,lit_words)+Q.packets(f,False,lit_words)
        off,prof=select(w[use],natural[:,use],pk,h,cc)
        wa=(w+np.asarray(off,dtype=np.int64)@natural)%P
        raw={tuple(k):v for k,v in b['raw_cache']}
        assert wa@raw[FIRST]%P==0
        out['new_axis']=dict(q77_coefficient=1,offsets_on_natural_triple=off,profile=prof,
                             literal_functional=wa.tolist())
        save()
        pr,z=compress(fold(pk,wa[use],0),h,emit=True,nrows=1)
        cc.meter('polynomial_compression',sum(pr['arithmetic_work']))
        pp=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in z]
        plan=Q.FactoredPlan(f,h,{r[2] for r in pp})
        g=graph(plan,pp)
        dat,ids,md=build_masks(f,plan,pp,g,cc,{})
        out.update(packet_compression=pr,mask=md,moves_before_fused=cc.used)
        save()
        b0,nodes=fused(f,plan,pp,lo[1],g,dat,ids,cc,out['fused_progress'])
        del dat,ids
        rp=q.out.with_name(q.out.stem+'-dots.json')
        rp.write_text(json.dumps(dict(pre_normalization=[(j,p,x) for (j,p),x in sorted(b0.items())]),
                                 sort_keys=True)+'\n')
        out['dot_digest']=N.W.digest(rp)
        save()
        ck=literal_check(f,plan,pp,lo[1],g[0],b0,[j for j in nodes if plan.path[j][1]>=0],cc)
        assert ck.get('compared_nonzero') and ck['root_path']
        out['literal_branch']=ck
        rhs,s0=make_seeds(f,plan,g[0],b0,pp,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',s0['moves'])
        X,s1=right_reverse(f,plan,rhs,cc)
        ns=n['copy_normalization']['unit_norms']
        assert ns==[13051,37000,47986,50510]
        vals=[]
        for j,u in enumerate(hi):
            ew=B.S.weyl(f,u)
            cc.meter('right_norm_control_terms',len(ew))
            assert projection_form(f,u,ew)==ns[j]
            cc.meter('native_right_projection_terms',len(u))
            vals.append(sum(v*X.get(k,0) for k,v in u.items())*pow(ns[j],-1,P)%P)
        assert vals[0]==0
        row=(np.asarray(vals[1:],dtype=np.int64)-np.asarray(off,dtype=np.int64)@G)%P
        coef=np.asarray(s['modular_solution'],dtype=np.int64)
        hh=int(row@Q.T.inverse(G)%P@np.array([42020,37910,45161],dtype=np.int64)%P)
        assert hh==int(row@coef%P)
        Y=(63246-hh)%P
        w=(-row@Q.T.inverse(G))%P
        plus=(W[1]+w@natural)%P
        assert sorted([*range(77),78,79,77])==list(range(80))
        new_aug=R79*Y%P
        out.update(affine_q77_raw_values=vals,right0_control=0,q77_raw_triple=row.tolist(),
                   right_seeds=s0,right_transpose=s1,q77_old_witness=hh,remaining_modular_residue=Y,
                   residual_functional=plus.tolist(),residual_offsets_on_triple=w.tolist(),
                   residual_support=int(np.count_nonzero(plus)),chosen79_augmented_unit=new_aug,
                   natural_append_sign=1,modular_zero_not_exact=True)
    except ERRORS as e:
        out['blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
