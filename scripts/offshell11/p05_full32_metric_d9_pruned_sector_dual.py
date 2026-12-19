#!/usr/bin/env python3
"""Compare two support-masked sector routes, then run one bounded whole-block dual."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_sector_dual_preflight import (
    A,B,N,P,Q,ERRORS,inputs,alternative,T,Compressed,make_seeds,LIVE)
from p05_full32_metric_d9_missing_q72 import old
from p05_full32_metric_d9_schur_continuation import mix
from p05_full32_metric_b8_traceless_shapovalov import projection_form

SEAL='63f97cd64e4eb2113c73160fc6106da419ea67912efdc396e7ee6ffc4682728d'
LEDGER='413f58cab08076db1fd6e251798e776ad852baa39f396374cdbacbf19684cf0c'
SMALL='21111'
LARGE='31111'
ONE_MASK_CAP=2_000_000


class Budget:
    def __init__(self,pre):
        self.pre=pre
        self.parts=defaultdict(int)
        self.used=pre
    def meter(self,tag,n):
        self.parts[tag]+=n
        self.used+=n
        if self.used>Q.CAP:
            raise RuntimeError(('sector arithmetic cap',tag,self.used,Q.CAP))
    def note(self):
        return dict(self.parts)


def graph(plan,pk):
    rows=defaultdict(list)
    for i,(_,_,w,*r) in enumerate(pk):
        if w in plan.targets:
            rows[w].append(i)
    needed={j for w in rows for j in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            needed.add(j)
    parents=defaultdict(list)
    for j in sorted(needed):
        parents[plan.path[j][1]].append(j)
    return rows,needed,parents


def backward_masks(f,plan,pk,rows,needed,cc):
    # Structural preimage of each local or downstream exterior key. No
    # cancellation is used when constructing these masks.
    reverse=[]
    for r in f.F.down:
        to=[[] for _ in range(32)]
        for i,ls in enumerate(r):
            for j,c in ls:
                if c%P:
                    assert i!=j, ('root diagonal in weight basis',i,j)
                    to[j].append(1<<i)
        reverse.append((to,sum(1<<j for j,v in enumerate(to) if v)))
    keep={}
    total=0
    pre_cache={}
    peak=0
    count=0
    for j in sorted(needed,reverse=True):
        w=plan.path[j][0]
        v=keep.setdefault(j,set())
        for p in rows.get(w,[]):
            q=pk[p][4]
            cc.meter('mask_local_entries',len(q))
            n=len(v)
            v.update(q)
            total+=len(v)-n
        pa=plan.path[j][1]
        if pa>=0:
            nr=plan.path[j][2]
            rev,om=reverse[nr]
            vp=keep.setdefault(pa,set())
            for key in v:
                cc.meter('mask_keys_propagated',1)
                token=(nr,key)
                b=pre_cache.get(token)
                if b is None:
                    y=key & om
                    out=[]
                    while y:
                        b=y&-y;y-=b
                        n=b.bit_length()-1
                        other=key^b
                        cc.meter('mask_preimage_root_tests',len(rev[n]))
                        out.extend(other|x for x in rev[n] if not other&x)
                    b=tuple(out)
                    if len(pre_cache)<150_000:pre_cache[token]=b
                cc.meter('mask_union_predecessors',len(b))
                n=len(vp)
                vp.update(b)
                total+=len(vp)-n
                if total>ONE_MASK_CAP:
                    raise RuntimeError(('mask live-entry cap',j,total,ONE_MASK_CAP))
        peak=max(peak,len(v))
        count+=1
    return keep,dict(total_mask_entries=total,largest_mask=peak,paths=count,
                     cached_one_step_preimages=len(pre_cache))


def compact_forward(f,plan,pk,e,g,mask,cc):
    rows,_,children=g
    out={}
    peak=0
    kept=dropped=number_dots=intersect_top=0
    sample=[]
    def visit(j,v,held):
        nonlocal peak,kept,dropped,number_dots
        held+=len(v)
        peak=max(peak,held)
        if held>LIVE:raise RuntimeError(('pruned exterior live-entry cap',j,held))
        w=plan.path[j][0]
        nonzero=False
        for p in rows.get(w,[]):
            x=pk[p][4]
            a,b=(x,v) if len(x)<len(v) else (v,x)
            cc.meter('exterior_packet_dot_terms',len(a))
            z=sum(c*b.get(k,0) for k,c in a.items())%P
            number_dots+=1
            if z:
                out[j,p]=z
                nonzero=True
        if nonzero:
            sample.append(j)
        for k in children[j]:
            rt=f.F.down[plan.path[k][2]]
            vv={}
            for m,c in v.items():
                terms=Q.B.B.ext_act(m,rt)
                cc.meter('exterior_transition_candidates',len(terms))
                for a,b in terms.items():
                    if a in mask[k]:
                        kept+=1
                        Q.B.push(vv,a,c*b)
                    else:dropped+=1
            if vv:visit(k,vv,held)
    for j in children[-1]:
        cc.meter('top_seed_intersection',len(e))
        v={k:c for k,c in e.items() if k in mask[j]}
        intersect_top+=len(v)
        if v:visit(j,v,0)
    return out,dict(retained_edges=kept,discarded_edges=dropped,live_entry_peak=peak,
                    dots=number_dots,left_nonzero_dots=len(out),retained_highest_entries=intersect_top),sample


def literal_check(f,plan,pk,e,rows,vals,sample,cc):
    # Recompute one shortest actual nonzero branch without pruning, and
    # compare ALL its packet dots, not only the one proving support.
    def path(j):
        x=[]
        while plan.path[j][1]>=0:
            x.append(plan.path[j][2])
            j=plan.path[j][1]
        return x[::-1]
    if not sample:return dict(no_nonzero_branch_found=True)
    j=min(sample,key=lambda j:(len(path(j)),j))
    v=e.copy()
    for a in path(j):
        out={}
        rt=f.F.down[a]
        for k,c in v.items():
            ts=Q.B.B.ext_act(k,rt)
            cc.meter('literal_validation_transitions',len(ts))
            for m,z in ts.items():Q.B.push(out,m,z*c)
        v=out
    act=[]
    for p in rows[plan.path[j][0]]:
        k=pk[p][4]
        t,u=(k,v) if len(k)<len(v) else (v,k)
        cc.meter('literal_validation_dot_terms',len(t))
        a=sum(c*u.get(j,0) for j,c in t.items())%P
        assert a==vals.get((j,p),0)
        act.append((p,a))
    assert any(a for _,a in act)
    return dict(node=j,root_path=path(j),literal_packet_dots=act,
                unpruned_exterior_support=len(v),compared_nonzero=True)


def right_reverse(f,plan,seed,cc):
    # Literal matrix transpose in the unscaled monomial basis.
    # In each sorted symmetric slot, its multiplicity is the count
    # of the PREDECESSOR's replaced index.
    invsp={};invvec={}
    for r in (-u for u in Q.B.ROOTS):
        z=[[] for i in range(32)]
        for i,v in enumerate(f.spin_terms[r]):
            for j,d in v:z[j].append((i,d))
        invsp[r]=z
        z=[[] for i in f.vec_terms[r]]
        for i,v in enumerate(f.vec_terms[r]):
            for j,d in v.items():z[j].append((i,d))
        invvec[r]=z
    def pre(k,r):
        x=k[:3];v=k[3];w=k[4]
        o={}
        c=Counter(x)
        for t in c:
            j=x.index(t)
            for a,b in invsp[r][t]:
                cc.meter('right_predecessor_root_tests',1)
                d=c[t] if a==t else c.get(a,0)+1
                Q.B.push(o,(*sorted((*x[:j],a,*x[j+1:])),v,w),b*d)
        for a,b in invsp[r][v]:
            cc.meter('right_predecessor_root_tests',1)
            Q.B.push(o,(*x,a,w),b)
        for a,b in invvec[r][w]:
            cc.meter('right_predecessor_root_tests',1)
            Q.B.push(o,(*x,v,a),b)
        return o
    need=set(seed)
    for i in list(need):
        j=i
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            need.add(j)
    a={j:v.copy() for j,v in seed.items()}
    live=sum(map(len,a.values()))
    peak=live
    if live>LIVE:raise RuntimeError(('dual initial live-entry cap',live))
    top={}
    probes=0
    for j in sorted(need,reverse=True):
        v=a.pop(j,{})
        w,p,n=plan.path[j]
        if p<0:
            for k,c in v.items():Q.B.push(top,k,c)
        else:
            q=a.setdefault(p,{})
            r=-Q.B.ROOTS[n]
            for k,c in v.items():
                es=pre(k,r)
                if probes<128:
                    # Compare the literal transpose coefficient against
                    # direct full five-slot action at the actual seed keys.
                    for m,d in es.items():
                        assert f.act(m,r).get(k,0)==d
                        probes+=1
                cc.meter('right_transpose_transitions',len(es))
                for m,d in es.items():
                    old=len(q)
                    Q.B.push(q,m,c*d)
                    live+=len(q)-old
                    if live>LIVE:raise RuntimeError(('right dual live-entry cap',live,j))
            peak=max(peak,live)
        live-=len(v)
    assert live==0
    return top,dict(peak=peak,paths=len(need),sampled_literal_right_coefficients=probes,highest_entries=len(top))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume-small',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    x,xa=alternative()
    targeted=Q.DOC/'p05_full32_metric_d9_genuine_missing_q72-20261203'
    paths=[targeted.with_name(targeted.name+k) for k in ('.json','-ledger.json')]
    assert list(map(N.W.digest,paths))==[SEAL,LEDGER]
    assert A.load(paths[0])['all_available_zero']
    W=np.asarray(x['s_functional'],dtype=np.int64)
    use=np.flatnonzero(W)
    words,_=inputs()
    out=dict(schema='p05-d9-structural-exterior-pruned-sector-v1',anchor=SEAL,unit75=xa['alternate_unit_75'],
             target_residual=xa['target_residue'],prime=P,cached_control=x['raw_corrected_control'],
             profiles=[],no_blind_copy=True,no_unchanged_tree_replay=True)
    d=Compressed([words[42+j] for j in use],W[None,use],(1,),lambda _:None)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        z=a.out.with_suffix('.tmp');z.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        z.replace(a.out)
    profiles=[]
    prior=None
    if a.resume_small:
        prior=A.load(a.resume_small)
        assert prior['anchor']==SEAL and prior['bounded_route']==SMALL and 'right' not in prior
        assert len(prior['profiles'])==2 and 'mask live-entry cap' in prior['profiles'][1]['blocker']
        assert prior['literal_small_branch']['compared_nonzero']
        out['transient_left_table_recovery']=N.W.digest(a.resume_small)
        out['archived_large_preflight']=prior['profiles'][1]
    for name in ((SMALL,) if prior else (SMALL,LARGE)):
        block=(T,name,0,0,'full')
        run=dict(highest=name)
        out['profiles'].append(run);save()
        cc=None
        try:
            f,lo,hi,n,(pk,prep),_=d.prep(block)
            assert len(lo)==1
            cc=Budget(prep['pre_moves'])
            plan=Q.FactoredPlan(f,tuple(map(int,name)),{p[2] for p in pk})
            rg=graph(plan,pk)
            run.update(packet_prep=prep['pre_moves'],packet_count=len(pk),
                       abstract_gram_work=plan.work,planned_nodes=len(rg[1]),right_copies=len(hi),
                       norm_units=[int(r[j]) for j,r in enumerate(
                           n['copy_normalization']['original_highest_copy_gram'])])
            save()
            m,pf=backward_masks(f,plan,pk,rg[0],rg[1],cc)
            run.update(backward=pf,construction_moves=cc.used-prep['pre_moves'],
                       budget_after_masks=Q.CAP-cc.used)
            profiles.append((cc.used,name,f,lo,hi,n,pk,plan,rg,m,cc,run))
        except ERRORS as exc:
            run['blocker']=repr(exc)
        if cc is not None:
            run.update(metered_parts=cc.note(),preflight_total=cc.used)
        save()
        print('profile',name,run.get('backward'),run.get('blocker'),run.get('preflight_total'),flush=True)
    if not profiles:
        out['blocked_before_contraction']=True
        save()
        return
    _,name,f,lo,hi,n,pk,plan,rg,m,cc,run=min(profiles,key=lambda a:a[0])
    if prior:
        assert run==prior['profiles'][0]
    out['bounded_route']=name
    save()
    try:
        lc,lp,small=compact_forward(f,plan,pk,lo[0],rg,m,cc)
        out['exterior']=lp
        out['literal_small_branch']=literal_check(f,plan,pk,lo[0],rg[0],lc,small,cc)
        out['metered_parts']=cc.note()
        if prior:
            assert out['exterior']==prior['exterior']
            assert json.loads(json.dumps(out['literal_small_branch']))==prior['literal_small_branch']
            assert out['metered_parts']==prior['metered_parts']
        left_checkpoint=a.out.with_name(a.out.stem+'-left-table.json')
        left_checkpoint.write_text(json.dumps(dict(values=[(j,p,v) for (j,p),v in sorted(lc.items())],
                                                  meter=cc.note(),band=name),sort_keys=True)+'\n')
        out['left_table_sha256']=N.W.digest(left_checkpoint)
        save()
        sv,pf=make_seeds(f,plan,rg[0],lc,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',pf['moves'])
        out['seeds']=pf
        save()
        v,rr=right_reverse(f,plan,sv,cc)
        out['right']=rr
        U=np.asarray(n['copy_normalization']['change_matrix'],dtype=np.int64)
        g=Q.T.inverse(U)
        diag=run['norm_units']
        out['normalized_raw_S']=[]
        for j in range(len(hi)):
            sh=mix(hi,g[j])
            ni=pow(diag[j],-1,P)
            assert projection_form(f,sh,B.S.weyl(f,sh))==diag[j]
            cc.meter('raw_panel_pairing_terms',len(sh))
            q=sum(x*v.get(a,0) for a,x in sh.items())*ni%P
            out['normalized_raw_S'].append(dict(id=(T,name,0,j,'full'),S=q,norm_inverse=ni,
                                                 orthogonal_to_raw=g[j].tolist()))
        # Same old block members are independent controls and excluded as
        # potential new columns when they are already known zero.
        row0=out['normalized_raw_S'][0]['S']
        row1=out['normalized_raw_S'][1]['S']
        assert row0==row1==0, ('cached S block checks',row0,row1)
        out['cached_raw_block_controls']=[row0,row1]
        gain=next((c for c in out['normalized_raw_S'] if c['S']),None)
        if gain:
            out.update(natural_unit_76=xa['alternate_unit_75']*gain['S']%P,gain=gain,
                       exact_rows=list(range(76)),modular_coefficient=xa['target_residue']*pow(gain['S'],-1,P)%P)
        else:
            out['tested_block_zero_only_mod_prime']=True
    except ERRORS as ex:
        out['route_blocker']=repr(ex)
    out.update(metered_parts=cc.note(),total_moves=cc.used,no_full_image_exclusion=True)
    save()


if __name__=='__main__':
    main()
