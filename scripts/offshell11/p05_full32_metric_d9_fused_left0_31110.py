#!/usr/bin/env python3
"""One fixed left seed with fused structural-mask and amplitude descent."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_memoized_two_form_31110 import (
    A,B,N,P,Q,ERRORS,inputs,alternative,F,Compressed,Budget,graph,
    build_masks,literal_check,make_seeds,validate_highs,ID,LIVE)
from p05_full32_metric_d9_pruned_sector_dual import right_reverse,projection_form

PREF='4bacc9ce7d9d8e9e5791e1f934d6d90051aae32358ee015e72c883be047c0561'
ORIG='1bc1fb5c3444cc8c575e6b0ea1af612696c1853e0fd36c0bcf6c70b593fc31cc'
CHARGE=5_905_815
REMAIN=9_094_185


def fused(f,plan,pk,e,rg,data,masks,cc,progress):
    bands,_,children=rg
    left={}
    visit_order=[]
    dropped=kept=cancelled=peak=dots=0
    stored=sum(len(v) for v in data)
    def walk(j,v,held):
        nonlocal dropped,kept,cancelled,peak,dots
        held+=len(v)
        peak=max(peak,held+stored)
        if peak>LIVE:
            raise RuntimeError(('fused left masks and amplitudes live cap',peak,LIVE,j))
        progress.update(last_node=j,retained_edges=kept,dropped_edges=dropped,
                        cancelled_after_sum=cancelled,nonzero_dots=len(left),dots=dots,peak=peak)
        w=plan.path[j][0]
        has=False
        for p in bands.get(w,()):
            x=pk[p][4]
            a,b=(x,v) if len(x)<len(v) else (v,x)
            if cc.used+len(a)>Q.CAP:
                progress.update(last_node=j,packet=p,retained_edges=kept,dropped_edges=dropped,
                                cancelled_after_sum=cancelled,nonzero_dots=len(left),dots=dots,
                                peak=peak,completed=False,move_demand=len(a))
            cc.meter('fused_left_packet_dot_terms',len(a))
            q=sum(c*b.get(k,0) for k,c in a.items())%P
            dots+=1
            if q:
                has=True
                left[j,p]=q
        if has:
            visit_order.append(j)
        for k in children[j]:
            r=f.F.down[plan.path[k][2]]
            ic=data[masks[k]]
            tmp={}
            for key,c in v.items():
                rr=Q.B.B.ext_act(key,r)
                if cc.used+len(rr)>Q.CAP:
                    progress.update(last_node=j,child_node=k,last_source_mask=key,
                                    retained_edges=kept,dropped_edges=dropped,
                                    cancelled_after_sum=cancelled,nonzero_dots=len(left),
                                    dots=dots,peak=peak,completed=False,move_demand=len(rr))
                cc.meter('fused_left_signed_transition_tests',len(rr))
                for t,b in rr.items():
                    if t in ic:
                        kept+=1
                        tmp[t]=(tmp.get(t,0)+c*b)%P
                    else:dropped+=1
            # Do not cull any coefficient or infer vanishing before all
            # of the exact modular contributions to this node have landed.
            w0={k:c for k,c in tmp.items() if c}
            cancelled+=len(tmp)-len(w0)
            if w0:
                walk(k,w0,held)
    for j in children[-1]:
        cc.meter('fixed_left_highest_intersection',len(e))
        v={m:c for m,c in e.items() if m in data[masks[j]]}
        if v:walk(j,v,0)
    progress.update(retained_edges=kept,dropped_edges=dropped,cancelled_after_sum=cancelled,
                    nonzero_dots=len(left),dots=dots,peak=peak,completed=True)
    return left,visit_order


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--recover-unpersisted-left',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    d=Q.DOC/'p05_full32_metric_d9_genuine_memoized_31110-20261203'
    h=d.with_suffix('.json');l=d.with_name(d.name+'-ledger.json')
    assert (N.W.digest(h),N.W.digest(l))==(PREF,ORIG)
    previous=A.load(l)
    assert previous['moves_after_masks']==CHARGE and Q.CAP-CHARGE==REMAIN
    x,ax=alternative()
    W=np.asarray(x['s_functional'],dtype=np.int64)
    use=np.flatnonzero(W)
    words,_=inputs()
    cache=Compressed([words[42+j] for j in use],W[None,use],(1,),lambda k:None)
    out=dict(schema='p05-d9-fused-two-form-31110-left0-v1',parent=PREF,unit75=34532,prime=P,
             fixed_left=0,other_left_unread=True,mask_and_preparation_charge=CHARGE,
             remaining_original_budget=REMAIN,old_edge_spool_untouched=True,no_forecast_replay=True,
             no_raw_closed_control_replay=True,fused_progress={})
    cc=None
    recovery=None
    if a.recover_unpersisted_left:
        recovery=A.load(a.recover_unpersisted_left)
        assert recovery['parent']==PREF and recovery['fused_progress']['completed']
        assert not recovery.get('right_seeds') and not recovery.get('four_normalized_S_values')
        out['recover_unpersisted_left']=N.W.digest(a.recover_unpersisted_left)
    st=monotonic()
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if cc:
            out.update(total_charged=cc.used,counters=cc.note())
        u=a.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    save()
    try:
        f,lo,hi,n,(pk,pr),_=cache.prep(ID)
        cc=Budget(pr['pre_moves'])
        plan=Q.FactoredPlan(f,(3,1,1,1,0),{q[2] for q in pk})
        rg=graph(plan,pk)
        data,masks,meta=build_masks(f,plan,pk,rg,cc,{})
        assert cc.used==CHARGE and meta==previous['memoized_masks']
        out['mask_regenerated_and_bound']=meta
        save()
        v,path=fused(f,plan,pk,lo[0],rg,data,masks,cc,out['fused_progress'])
        if recovery is not None:
            assert out['fused_progress']==recovery['fused_progress'] and cc.used==recovery['total_charged']
        cp=a.out.with_name(a.out.stem+'-dots.json')
        cp.write_text(json.dumps(dict(dots=[(j,p,w) for (j,p),w in sorted(v.items())],
                                      charge=cc.used,highest=0,phase='left-only'),sort_keys=True)+'\n')
        out['left_dot_digest']=N.W.digest(cp)
        save()
        path=[j for j in path if plan.path[j][1]>=0]
        z=literal_check(f,plan,pk,lo[0],rg[0],v,path,cc)
        assert z.get('compared_nonzero') and z['root_path']
        out['literal_packet_control']=z
        save()
        # The old three-copy 31100 control is not read again. Actual norms
        # and lowering conventions are checked on this distinct block.
        norm=n['copy_normalization']['unit_norms']
        assert norm==[13051,37000,47986,50510]
        for k,u in enumerate(hi):
            a0=B.S.weyl(f,u)
            cc.meter('right_norm_control_terms',len(a0))
            assert projection_form(f,u,a0)==norm[k]
        out['native_norms']=norm
        save()
        sv,r=make_seeds(f,plan,rg[0],v,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',r['moves'])
        out['right_seeds']=r
        save()
        del data,masks
        top,rr=right_reverse(f,plan,sv,cc)
        val=[]
        for j,u in enumerate(hi):
            cc.meter('native_right_highest_pairing',len(u))
            ni=pow(norm[j],-1,P)
            q=sum(c*top.get(k,0) for k,c in u.items())*ni%P
            val.append(dict(id=(F,'31110',0,j,'full'),norm_inverse=ni,S=q))
        out.update(four_normalized_S_values=val,right_transpose=rr,abstract_work=plan.work)
        g=next((q for q in val if q['S']),None)
        if g:
            out.update(natural_unit76=34532*g['S']%P,gain=g,certified_rows=list(range(76)),
                       modular_coefficient=ax['target_residue']*pow(g['S'],-1,P)%P)
        else:
            out['fixed_left_zero_only_mod_prime']=True
    except ERRORS as e:
        out['blocker']=repr(e)
        out['park_31110_without_more_runs']=True
    save()


if __name__=='__main__':
    main()
