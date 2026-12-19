#!/usr/bin/env python3
"""Full-preimage reuse and metered feasibility for the literal two-form 31110 block."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from pathlib import Path
from struct import Struct
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_two_form_block_dual import (
    A,B,N,P,Q,ERRORS,inputs,alternative,F,Compressed,Budget,graph,
    literal_check,make_seeds,LIVE,validate_highs)

OLD='9edc3789eda948f71a12b38f31107ae0170c15e8804cb33da6342d7262e6917b'
OLD_AUD='8669fc31eda843ece7c1de99ba20a50b55c65e9295f2b5962d59e1859cedbf67'
ID=(F,'31110',0,0,'full')
REC=Struct('<IIHB')
CHECK_RESERVE=180_000


def build_masks(f,plan,pk,rg,cc,out):
    bands,need,_=rg
    ssp=[]
    for R in f.F.down:
        z=[[] for _ in range(32)]
        for i,row in enumerate(R):
            for j,c in row:
                assert i!=j and c%P
                z[j].append(1<<i)
        ssp.append((z,sum(1<<i for i,a in enumerate(z) if a)))
    pool={}
    data=[]
    nlive=0
    peak=0
    uniq={}
    local={}
    masks={}
    wait=defaultdict(set)
    typ={}
    sample=None
    hits=0
    discarded_unions=0
    def intern(w):
        nonlocal nlive,peak
        k=pool.get(w)
        cc.meter('intern_probes',1)
        if k is None:
            k=len(data)
            pool[w]=k;data.append(w)
            nlive+=len(w);peak=max(peak,nlive)
            if nlive>LIVE:raise RuntimeError(('memoized mask and preimage live cap',nlive,LIVE))
        return k
    def pred(r,i):
        nonlocal sample,hits
        a=(r,i)
        cc.meter('whole_preimage_cache_probes',1)
        if a in uniq:
            hits+=1
            return uniq[a]
        columns,bits=ssp[r]
        S=set()
        for w in data[i]:
            cc.meter('preimage_child_keys',1)
            rem=w&bits
            while rem:
                u=rem&-rem;rem-=u
                t=w^u
                ar=columns[u.bit_length()-1]
                cc.meter('preimage_root_probes',len(ar))
                for x in ar:
                    if not t&x:
                        j=t|x
                        S.add(j)
                        if sample is None:sample=(r,i,w,j)
        z=intern(frozenset(S))
        uniq[a]=z
        return z
    for j in sorted(need,reverse=True):
        w,parent,r=plan.path[j]
        if w not in local:
            v=set()
            for k in bands.get(w,()):
                q=pk[k][4]
                cc.meter('packet_local_mask_entries',len(q))
                v.update(q)
            local[w]=intern(frozenset(v))
        V={local[w]}
        keys=wait.pop(j,set())
        for c in sorted(keys):V.add(pred(*c))
        discarded_unions+=len(keys)+1-len(V)
        expr=tuple(sorted(V))
        cc.meter('parent_expression_probes',1)
        if len(V)==1:
            k=next(iter(V))
        elif expr in typ:
            k=typ[expr]
        else:
            x=set()
            for i in expr:
                cc.meter('unique_parent_mask_union_entries',len(data[i]))
                x.update(data[i])
            if nlive+len(x)>LIVE:raise RuntimeError(('transient mask union live cap',nlive,len(x),LIVE))
            peak=max(peak,nlive+len(x))
            k=intern(frozenset(x));typ[expr]=k
        masks[j]=k
        if parent>=0:
            lead=(r,k)
            cc.meter('parent_edge_requests',1)
            if lead in wait[parent]:discarded_unions+=1
            wait[parent].add(lead)
        if len(masks)%64==0:
            out.update(mask_nodes=len(masks),live_cache_and_masks=nlive,whole_preimage_keys=len(uniq))
    assert not wait and sample
    r,i,w,j=sample
    assert j in data[uniq[r,i]] and w in data[i]
    L=f.F.down[r]
    z=Q.B.B.ext_act(j,L).get(w,0)
    assert z
    delta1=j&~w;delta2=w&~j
    assert delta1.bit_count()==delta2.bit_count()==1
    t=j^delta1
    i1=delta1.bit_length()-1;i2=delta2.bit_length()-1
    cs=dict(L[i1])[i2]
    literal=cs*Q.T.sign_insert(t,i1)*Q.T.sign_insert(t,i2)%P
    tr=[[] for _ in range(32)]
    for a,d in enumerate(L):
        for b,c in d:tr[b].append((a,c))
    ta=Q.B.B.ext_act(w,tr).get(j,0)
    assert literal==z==ta
    cc.meter('literal_cached_preimage_validation',3)
    return data,masks,dict(
        mask_nodes=len(masks),whole_preimage_keys=len(uniq),whole_preimage_hits=hits,
        distinct_immutable_sets=len(data),live_cache_and_masks=nlive,peak_cache_and_masks=peak,
        deduplicated_parent_contributions=discarded_unions,logical_mask_entries=sum(len(data[t]) for t in masks.values()),
        literal_cached_edge=dict(root_index=r,child=w,parent=j,drop_index=i1,add_index=i2,
                                 literal_signed_coeff=z,transpose_signed_coeff=ta))


def forecast_exterior(f,plan,pk,lo,rg,data,masks,cc,path,out):
    # Structural reachability is costed before amplitude contraction.
    # Spill only retained signed edges; the left pass reuses these exact
    # edges, not a second root-action scan. One stream covers both lefts.
    bands,_,children=rg
    records={}
    predict=[0,0]
    count=[0,0]
    dots=[0,0]
    dot_bound=[0,0]
    peak=0
    bynode={}
    spool=path.open('wb')
    maskentries=sum(map(len,data))
    def visit(j,q,held):
        nonlocal peak
        held+=len(q)
        peak=max(peak,held+maskentries)
        if peak>LIVE:raise RuntimeError(('memo forecast live cap',j,peak,LIVE))
        lengths=[sum(bool(v&(1<<i)) for v in q.values()) for i in (0,1)]
        bynode[j]=lengths
        w=plan.path[j][0]
        for k in bands.get(w,()):
            for i in (0,1):
                dot_bound[i]+=min(lengths[i],len(pk[k][4]))
                dots[i]+=bool(lengths[i])
        for k in children[j]:
            nxt={}
            rt=f.F.down[plan.path[k][2]]
            m=data[masks[k]]
            b=spool.tell()
            c0=c1=0
            for src,flag in q.items():
                d=Q.B.B.ext_act(src,rt)
                cc.meter('forecast_exterior_transition_tests',len(d))
                for dst,z in d.items():
                    if dst in m:
                        nxt[dst]=nxt.get(dst,0)|flag
                        spool.write(REC.pack(src,dst,z,flag))
                        cc.meter('retained_signed_edge_spool_entries',1)
                        c0+=bool(flag&1);c1+=bool(flag&2)
            r=(spool.tell()-b)//REC.size
            records[k]=(b,r)
            count[0]+=c0;count[1]+=c1
            # Reading the shared stream and coefficient adds are
            # accounted separately and conservatively per left.
            predict[0]+=r+c0
            predict[1]+=r+c1
            if nxt:visit(k,nxt,held)
    try:
        root=next(iter(children[-1]))
        at={}
        for i in (0,1):
            for j in lo[i]:
                cc.meter('forecast_highest_intersection',1)
                if j in data[masks[root]]:
                    at[j]=at.get(j,0)|(1<<i)
        visit(root,at,0)
    finally:
        spool.close()
    out.update(exterior_forecast=dict(records=sum(t[1] for t in records.values()),
                  candidate_edges_by_left=count,packet_dot_terms_upper=dot_bound,packet_dot_counts=dots,
                  amplitude_and_dot_move_bounds=[predict[i]+dot_bound[i] for i in (0,1)],
                  forecast_peak_with_masks=peak,nonempty_paths=len(bynode),
                  spool_bytes=path.stat().st_size))
    return records,bynode


def replay_edges(f,plan,pk,lo,rg,path,records,which,cc):
    bands,_,children=rg
    a={}
    with path.open('rb') as s:
        def go(j,v):
            w=plan.path[j][0]
            for p in bands.get(w,()):
                e=pk[p][4]
                n,q=(v,e) if len(v)<len(e) else (e,v)
                cc.meter('literal_packet_dot_terms',len(n))
                x=sum(c*q.get(k,0) for k,c in n.items())%P
                if x:a[j,p]=x
            for k in children[j]:
                start,n=records.get(k,(0,0))
                if not n:continue
                s.seek(start)
                # Read one edge group before descending.
                block=s.read(n*REC.size)
                z={}
                for u,t,c,flag in REC.iter_unpack(block):
                    cc.meter('retained_edge_read',1)
                    if flag&(1<<which):
                        cc.meter('exterior_amplitude_accumulation',1)
                        if u in v:Q.B.push(z,t,c*v[u])
                if z:go(k,z)
        for j in children[-1]:go(j,lo[which].copy())
    return a


def right_env(f,plan,bands,pk,cc):
    # Structural dual envelope shared by every selected exterior seed.
    # Fourier slot transpose is implemented in the exact unscaled
    # monomial basis (predecessor counts for symmetric variables).
    sp={};vc={}
    for r in (-x for x in Q.B.ROOTS):
        A0=[[] for _ in range(32)]
        for i,a in enumerate(f.spin_terms[r]):
            for j,c in a:A0[j].append((i,c))
        sp[r]=A0
        a0=[[] for _ in f.vec_terms[r]]
        for i,b in enumerate(f.vec_terms[r]):
            for j,c in b.items():a0[j].append((i,c))
        vc[r]=a0
    def pred(z,r):
        a=z[:3];b=z[3];v=z[4]
        d={}
        for j,n in Counter(a).items():
            k=a.index(j)
            for t,c in sp[r][j]:
                cc.meter('right_envelope_predecessor_tests',1)
                m=n if t==j else a.count(t)+1
                Q.B.push(d,(*sorted((*a[:k],t,*a[k+1:])),b,v),c*m)
        for j,c in sp[r][b]:
            cc.meter('right_envelope_predecessor_tests',1)
            Q.B.push(d,(*a,j,v),c)
        for j,c in vc[r][v]:
            cc.meter('right_envelope_predecessor_tests',1)
            Q.B.push(d,(*a,b,j),c)
        return d
    seeds={}
    need=set()
    sb=0
    for w,ps in bands.items():
        x=set()
        n=0
        for p in ps:
            q=pk[p][3]
            r=B.S.weyl(f,{(*u,k):c*y%P for u,c in q.items() for k,y in f.polar.items()})
            cc.meter('right_envelope_polynomial_duals',len(r))
            rr={f._rduals(u)[0] for u in r}
            x.update(rr);n+=len(rr)
        for j in plan.nodes[w]:
            seeds[j]=x.copy();need.add(j);sb+=n
    for j in list(need):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];need.add(j)
    pc={}
    bound=0
    live=sum(len(v) for v in seeds.values())
    peak=live
    cachedN=0
    probes=0
    for j in sorted(need,reverse=True):
        _,p,r=plan.path[j]
        keys=seeds.pop(j,set())
        live-=len(keys)
        if p<0:continue
        g=seeds.setdefault(p,set())
        r=-Q.B.ROOTS[r]
        for x in keys:
            k=(r,x)
            cc.meter('right_envelope_cache_probes',1)
            if k in pc:
                a=pc[k]
            else:
                a=pred(x,r);pc[k]=a
                cachedN+=len(a)
            bound+=1+len(a)
            old=len(g);g.update(a);live+=len(g)-old
            cc.meter('right_envelope_union_entries',len(a))
            peak=max(peak,live+cachedN)
            if peak>LIVE:raise RuntimeError(('right envelope/cache live cap',j,peak,LIVE))
            if probes<48:
                for m,c in a.items():
                    assert f.act(m,r).get(x,0)==c
                    probes+=1
    return pc,dict(seed_assembly_upper=sb,transpose_and_lookups_upper=bound,peak_with_cache=peak,
                   cached_right_transitions=cachedN,checked_literal_right_terms=probes)


def right_apply(plan,sv,pc,cc):
    need=set(sv)
    for j in list(need):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];need.add(j)
    t={}
    for j in sorted(need,reverse=True):
        d=sv.pop(j,{})
        _,p,r=plan.path[j]
        if p<0:
            for k,c in d.items():Q.B.push(t,k,c)
        else:
            v=sv.setdefault(p,{})
            r=-Q.B.ROOTS[r]
            for k,c in d.items():
                a=pc[r,k]
                cc.meter('right_transpose_preimage_lookups',1)
                cc.meter('right_transpose_accumulations',len(a))
                for x,y in a.items():Q.B.push(v,x,c*y)
    return t


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('spool',type=Path)
    a=p.parse_args()
    assert not a.out.exists() and not a.spool.exists()
    start=monotonic()
    D=Q.DOC/'p05_full32_metric_d9_genuine_two_form_sector_dual-20261203'
    l=D.with_name(D.name+'-ledger.json');v=D.with_suffix('.json')
    assert (N.W.digest(l),N.W.digest(v))==(OLD,OLD_AUD)
    past=A.load(l)
    assert len(past['profiles'][0]['unread_ids'])==8 and past['selected']=='31110'
    z,az=alternative()
    S=np.asarray(z['s_functional'],dtype=np.int64)
    use=np.flatnonzero(S)
    words,_=inputs()
    C=Compressed([words[42+i] for i in use],S[None,use],(1,),lambda k:None)
    out=dict(schema='p05-d9-memoized-two-form-31110-v1',parent=OLD_AUD,retained_unit=34532,
             prime=P,unread_pair_count=8,untouched_global_and_older_sectors=True,
             trace_mode='genuine two-form full quadric')
    cc=None
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if cc:
            out.update(total_charged=cc.used,meter=cc.note())
        u=a.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    save()
    try:
        f,lo,hi,n,(pk,pr),_=C.prep(ID)
        assert pr['pre_moves']==past['profiles'][0]['packet_prep']
        cc=Budget(pr['pre_moves'])
        plan=Q.FactoredPlan(f,(3,1,1,1,0),{p[2] for p in pk})
        rg=graph(plan,pk)
        assert len(rg[1])==past['profiles'][0]['planned_paths']==764
        out.update(preparation=pr['pre_moves'],chart_packets=len(pk),abstract_plan_work=plan.work,mask_pass={})
        save()
        data,masks,met=build_masks(f,plan,pk,rg,cc,out['mask_pass'])
        out['memoized_masks']=met
        out['moves_after_masks']=cc.used
        save()
        records,rows=forecast_exterior(f,plan,pk,lo,rg,data,masks,cc,a.spool,out)
        out['moves_after_exterior_forecast']=cc.used
        save()
        del data,masks
        pc,r=right_env(f,plan,rg[0],pk,cc)
        out['right_forecast']=r
        norms=n['copy_normalization']['unit_norms']
        assert norms==[13051,37000,47986,50510]
        # Independently recheck both selected-channel exterior seeds and
        # native right Gram once; include the cost prior to any selection.
        seedcheck,norms,gram=validate_highs(f,'31110',lo,hi,n,cc)
        out.update(verified_highest_seeds=seedcheck,native_norms=norms,norm_gram=gram,forecast_complete=True)
        bounds=[k+r['seed_assembly_upper']+r['transpose_and_lookups_upper']+
                sum(map(len,hi))+CHECK_RESERVE for k in out['exterior_forecast']['amplitude_and_dot_move_bounds']]
        out.update(forecast_route_bounds=bounds,forecast_charged=cc.used,budget_left=Q.CAP-cc.used)
        feasible=[i for i in (0,1) if cc.used+bounds[i]<=Q.CAP]
        if not feasible:
            out['no_feasible_left_under_checked_bounds']=True
            save()
            return
        choose=[0,1] if sum(bounds)+cc.used<=Q.CAP else [min(feasible,key=lambda i:bounds[i])]
        out.update(selected_left=choose,unchecked_left=[i for i in (0,1) if i not in choose],selected_panels=[])
        save()
        for i in choose:
            start_i=cc.used
            A0=replay_edges(f,plan,pk,lo,rg,a.spool,records,i,cc)
            take=[j for j,p in A0 if plan.path[j][1]>=0]
            lit=literal_check(f,plan,pk,lo[i],rg[0],A0,take,cc)
            assert lit['compared_nonzero']
            row=dict(left=i,literal_nonroot=lit,pruned_left_dots=len(A0))
            out['selected_panels'].append(row)
            save()
            sv,r0=make_seeds(f,plan,rg[0],A0,pk,Q.CAP-cc.used)
            cc.meter('right_seed_assembly',r0['moves'])
            v=right_apply(plan,sv,pc,cc)
            result=[]
            for j,k in enumerate(hi):
                cc.meter('raw_pairing_terms',len(k))
                ni=pow(norms[j],-1,P)
                s=sum(c*v.get(q,0) for q,c in k.items())*ni%P
                result.append(dict(id=(F,'31110',i,j,'full'),S=s,norm_inverse=ni))
            assert cc.used-start_i<=bounds[i]
            row.update(seeds=r0,reads=result,amplitude_stage_moves=cc.used-start_i)
            picked=next((q for q in result if q['S']),None)
            if picked:
                out.update(hit=picked,natural_unit76=34532*picked['S']%P,
                           modular_new_coefficient=az['target_residue']*pow(picked['S'],-1,P)%P,
                           exact_rows=list(range(76)))
                save()
                return
            save()
    except ERRORS as exc:
        out['blocker']=repr(exc)
    save()


if __name__=='__main__':
    main()
