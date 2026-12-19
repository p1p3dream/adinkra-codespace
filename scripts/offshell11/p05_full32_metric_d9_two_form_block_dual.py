#!/usr/bin/env python3
"""Coverage-guided, support-masked whole-block test on the two-form channel."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_pruned_sector_dual import (
    A,B,N,P,Q,ERRORS,inputs,alternative,Compressed,Budget,graph,
    compact_forward,literal_check,make_seeds,right_reverse,projection_form,LIVE)

F='two_form'
ANCHOR='babf165a90e84b52bafd75d40767f30a4d8304543e6645a10bbf2cb322391d46'
OPTIONS=('31110','32100')
CHARGED_META_LIMIT=2_000_000


def interned_masks(f,plan,pk,rows,needed,cc,progress):
    # Node IDs with equal immutable masks reference one physical mask.
    # Only distinct allocated entries count towards the same live cap.
    rev=[]
    for r in f.F.down:
        z=[[] for _ in range(32)]
        for i,L in enumerate(r):
            for j,c in L:
                if c%P:
                    assert i!=j
                    z[j].append(1<<i)
        rev.append((z,sum(1<<i for i,t in enumerate(z) if t)))
    pool={}
    # Mutable accumulation is charged until finalization.
    growing={}
    done={}
    local={}
    loc_count=0
    live=peak=0
    logical=0
    pre={}
    saved=0
    largest=0
    def bound(j):
        nonlocal peak
        peak=max(peak,live+loc_count)
        progress.update(physical_live=live+loc_count,physical_peak=peak,
                        logical_final_entries=logical,finished_nodes=len(done))
        if peak>LIVE:
            raise RuntimeError(('interned structural mask live cap',j,peak,LIVE))
    for j in sorted(needed,reverse=True):
        w,pa,r=plan.path[j]
        if w not in local:
            v=set()
            for k in rows.get(w,()):
                q=pk[k][4]
                cc.meter('local_packet_mask',len(q))
                v.update(q)
            local[w]=frozenset(v)
            loc_count+=len(v)
            bound(j)
        v=growing.pop(j,None)
        if v is None:
            m=local[w]
        else:
            cc.meter('local_mask_union',len(local[w]))
            old=len(v)
            v.update(local[w])
            live+=len(v)-old
            bound(j)
            m=frozenset(v)
            live-=len(v)
        old=pool.get(m)
        if old is None:
            pool[m]=m
            if m is not local[w]:
                live+=len(m)
        else:
            m=old
            saved+=len(m)
        done[j]=m
        logical+=len(m)
        largest=max(largest,len(m))
        bound(j)
        if pa<0:
            continue
        acc=growing.setdefault(pa,set())
        ts,ii=rev[r]
        for x in m:
            cc.meter('mask_child_keys',1)
            p=(r,x)
            v=pre.get(p)
            if v is None:
                y=x&ii
                u=[]
                while y:
                    d=y&-y;y-=d
                    z=x^d
                    ll=ts[d.bit_length()-1]
                    cc.meter('mask_root_predecessor_probes',len(ll))
                    u.extend(z|i for i in ll if not z&i)
                v=tuple(u)
                if len(pre)<150_000:
                    pre[p]=v
            cc.meter('mask_preimage_union',len(v))
            old=len(acc)
            acc.update(v)
            live+=len(acc)-old
            bound(j)
    assert not growing
    return done,dict(logical_entries=logical,distinct_mask_objects=len(pool),
                     reused_logical_entries=saved,largest_mask=largest,left_paths=len(done),
                     cached_preimages=len(pre),peak_mask_entries=peak)


def validate_highs(f,name,lo,hi,n,budget):
    w=Q.B.ew(tuple(2*int(x) for x in name))
    seeds=[]
    for i,v in enumerate(lo):
        assert v and all(m.bit_count()==8 and sum(Q.WW[j] for j in Q.T.subsets(m))==w
                         for m in v)
        counts=[]
        for r in Q.B.ROOTS:
            L=Q.B.B.mat_list(f.F.roots[r])
            y={}
            k=0
            for m,c in v.items():
                z=Q.B.B.ext_act(m,L)
                k+=len(z)
                budget.meter('literal_exterior_highest_tests',len(z))
                for j,d in z.items():Q.B.push(y,j,c*d)
            assert not y
            counts.append(k)
        seeds.append(dict(left=i,weight=int(w),entries=len(v),raising_moves=counts))
    norms=n['copy_normalization']['unit_norms']
    assert len(norms)==len(hi) and all(norms)
    grams=[]
    for i,v in enumerate(hi):
        r=[]
        for j,u in enumerate(hi):
            u0=B.S.weyl(f,u)
            budget.meter('literal_right_norm_pairings',len(u0))
            r.append(projection_form(f,v,u0))
        grams.append(r)
    assert np.array_equal(grams,np.diag(norms))
    return seeds,norms,grams


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    path=Q.DOC/'p05_full32_metric_d9_genuine_pruned_sector_dual-20261203.json'
    assert N.W.digest(path)==ANCHOR and A.load(path)['raw_block_residues']==[0]*10
    x,xa=alternative()
    W=np.asarray(x['s_functional'],dtype=np.int64)
    use=np.flatnonzero(W)
    words,_=inputs()
    prior={tuple(q['id']):q['S'] for q in x['read_pair_scan']}
    assert all(prior.get((F,'31100',0,j,'full'))==0 for j in range(3))
    out=dict(schema='p05-d9-two-form-sector-coverage-v1',anchor=ANCHOR,unit75=xa['alternate_unit_75'],
             target_residual=xa['target_residue'],prime=P,profiles=[],
             exhausted_31100=[dict(id=(F,'31100',0,j,'full'),S=0) for j in range(3)],
             cached_31100_control=dict(id=(F,'31100',0,2,'full'),q72=0,q73=56144,T=0,S=0),
             old_21111_not_replayed=True,old_31111_not_replayed=True,no_full_image_ceiling=True)
    cache=Compressed([words[42+j] for j in use],W[None,use],(1,),lambda k:None)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    save()
    usable=[]
    for name in OPTIONS:
        block=(F,name,0,0,'full')
        run=dict(highest=name,mask_progress={})
        out['profiles'].append(run)
        save()
        budget=None
        try:
            f,l,h,n,(pk,pr),_=cache.prep(block)
            untested=[(F,name,i,j,'full') for i in range(len(l)) for j in range(len(h))
                      if (F,name,i,j,'full') not in prior]
            rows=sorted({k[2] for k in untested})
            run.update(left_copies=len(l),right_copies=len(h),unread_ids=untested,packet_prep=pr['pre_moves'],
                       compressed_packets=len(pk),completed_pairs=len(l)*len(h)-len(untested))
            budget=Budget(pr['pre_moves'])
            gh=tuple(map(int,name))
            plan=Q.FactoredPlan(f,gh,{p[2] for p in pk})
            rg=graph(plan,pk)
            run.update(planned_paths=len(rg[1]),abstract_work=plan.work)
            save()
            M,report=interned_masks(f,plan,pk,rg[0],rg[1],budget,run['mask_progress'])
            run.update(mask=report,remaining_after_masks=Q.CAP-budget.used)
            # Measured mask cost plus an exterior footprint proxy for the
            # full unread left panel. Prior completed 31100 has no score.
            run['selection_score']=(budget.used+sum(len(l[i]) for i in rows)*len(rg[1]))/max(1,len(untested))
            if rows:
                usable.append((run['selection_score'],name,f,l,h,n,pk,plan,rg,M,rows,budget,run))
        except ERRORS as e:
            run['blocker']=repr(e)
        if budget:
            run.update(preflight_meter=budget.note(),total_preflight=budget.used)
        save()
        print('preflight',name,run.get('mask'),run.get('blocker'),run.get('total_preflight'),flush=True)
    if not usable:
        out['no_route_under_mask_preflight']=True
        out['no_contraction_launched']=True
        save()
        return
    _,name,f,l,h,n,pk,plan,rg,M,rows,cc,run=min(usable,key=lambda r:r[0])
    out.update(selected=name,selected_left_inputs=rows,panels=[])
    save()
    try:
        seedcheck,norms,gram=validate_highs(f,name,l,h,n,cc)
        out.update(literal_highest_seed_checks=seedcheck,native_norm_units=norms,right_norm_gram=gram)
        save()
        for i in rows:
            data=dict(left=i)
            out['panels'].append(data)
            lhs,lf,nodes=compact_forward(f,plan,pk,l[i],rg,M,cc)
            data['pruned_exterior']=lf
            depthpos=[j for j in nodes if plan.path[j][1]>=0]
            data['literal_branch']=literal_check(f,plan,pk,l[i],rg[0],lhs,depthpos or nodes,cc)
            data['meter_before_seed']=cc.used
            save()
            seeds,ret=make_seeds(f,plan,rg[0],lhs,pk,Q.CAP-cc.used)
            cc.meter('right_seed_assembly',ret['moves'])
            data['right_seeds']=ret
            save()
            v,rr=right_reverse(f,plan,seeds,cc)
            data['right_dual']=rr
            res=[]
            for j,z in enumerate(h):
                k=(F,name,i,j,'full')
                a1=pow(norms[j],-1,P)
                cc.meter('native_raw_pairing',len(z))
                q=sum(c*v.get(m,0) for m,c in z.items())*a1%P
                if k in prior:assert prior[k]==q
                res.append(dict(id=k,S=q,new=k not in prior,norm_inverse=a1))
            data['residues']=res
            out.update(metered=cc.note(),total_moves=cc.used)
            hit=next((q for q in res if q['S'] and q['new']),None)
            if hit:
                out.update(natural_unit_76=xa['alternate_unit_75']*hit['S']%P,gain=hit,
                           exact_rows=list(range(76)),modular_coefficient=xa['target_residue']*pow(hit['S'],-1,P)%P)
                save()
                return
            save()
        out['all_returned_new_residues_zero_mod_prime']=True
    except ERRORS as exc:
        out['route_blocker']=repr(exc)
    out.update(metered=cc.note(),total_moves=cc.used)
    save()


if __name__=='__main__':
    main()
