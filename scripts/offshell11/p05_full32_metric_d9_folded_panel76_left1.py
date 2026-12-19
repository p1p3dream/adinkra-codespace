#!/usr/bin/env python3
"""Support-reduced two-direction screen with one fused 31110 left-1 pass."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_memoized_two_form_31110 import (
    A,B,N,P,Q,ERRORS,inputs,F,Compressed,Budget,graph,
    build_masks,literal_check,make_seeds,LIVE)
from p05_full32_metric_d9_pruned_sector_dual import right_reverse,projection_form
from p05_full32_metric_d9_fold_64_66 import Dual
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_b8_traceless_block import weight_multiplicity
from p05_full32_metric_d9_nongauge_schur import J

PANEL='1a00b0cf6d02a4a7d94d0f77e4c0281f982c480a42ad195dc6f395d423000609'
AUDIT='aecfda3dd78a435afea3cb104be65fcb3c2155ddb76bea43166dfb1797a99140'
CARRY='06bc661eb52b0a50ef9dc414da5ed3acab47907423a1e257b6f66280aa6a9af3'
LEFT='79642a5638bbf8d74967d187b3135ce0597a330c702b0497d7ddefd121301097'
FIRST=(F,'31110',1,0,'full')
M=np.array([[1,0,8597,0],[1,0,37674,52752],[0,0,0,1],[0,1,0,0]],dtype=np.int64)


def fixed():
    p=Q.DOC/'p05_full32_metric_d9_genuine_panel76_joint-20261203'
    c=Q.DOC/'p05_full32_metric_d9_materialized_76_carry-20261203-ledger.json'
    l=Q.DOC/'p05_full32_metric_d9_genuine_fused_left1_31110-20261203-ledger.json'
    paths=[p.with_name(p.name+'-ledger.json'),p.with_suffix('.json'),c,l]
    assert list(map(N.W.digest,paths))==[PANEL,AUDIT,CARRY,LEFT]
    return tuple(map(A.load,paths))


def multi_left(f,plan,pp,e,rg,data,masks,out,cc):
    rows,_,children=rg
    n=len(pp)
    dots=[{} for _ in range(n)]
    nodes=[[] for _ in range(n)]
    kept=discarded=cancel=peak=0
    cached_entries=sum(len(x) for x in data)
    def walk(j,v,held):
        nonlocal kept,discarded,cancel,peak
        held+=len(v)
        peak=max(peak,held+cached_entries)
        if peak>LIVE:
            raise RuntimeError(('multi-direction fused live cap',peak,j))
        out.update(last_node=j,kept=kept,discarded=discarded,cancelled=cancel,peak=peak,
                   nonzero_dots=list(map(len,dots)))
        w=plan.path[j][0]
        for i in rows.get(w,()):
            for a,p in enumerate(pp):
                d=p[i][4]
                x,y=(d,v) if len(d)<len(v) else (v,d)
                if cc.used+len(x)>Q.CAP:
                    out.update(direction=a,packet=i,next_demand=len(x))
                cc.meter('shared_exterior_packet_dot_terms',len(x))
                c=sum(b*y.get(k,0) for k,b in x.items())%P
                if c:
                    dots[a][j,i]=c
                    nodes[a].append(j)
        for k in children[j]:
            dest=data[masks[k]]
            z={}
            rt=f.F.down[plan.path[k][2]]
            for key,a in v.items():
                terms=Q.B.B.ext_act(key,rt)
                if cc.used+len(terms)>Q.CAP:
                    out.update(child_node=k,exterior_source_key=key,next_demand=len(terms))
                cc.meter('once_shared_exterior_transition_tests',len(terms))
                for b,c in terms.items():
                    if b in dest:
                        kept+=1
                        z[b]=(z.get(b,0)+a*c)%P
                    else:
                        discarded+=1
            r={t:a for t,a in z.items() if a}
            cancel+=len(z)-len(r)
            if r:walk(k,r,held)
    for j in children[-1]:
        cc.meter('highest_left1_mask_intersection',len(e))
        v={m:q for m,q in e.items() if m in data[masks[j]]}
        if v:walk(j,v,0)
    out.update(kept=kept,discarded=discarded,cancelled=cancel,peak=peak,
               nonzero_dots=list(map(len,dots)),completed=True)
    return dots,nodes


def project_combine(H,Y):
    r=Q.B.minor(H)['rank']
    aug=Q.B.minor(np.column_stack((H,Y)))['rank']
    out=dict(rank=r,target_augmented_rank=aug)
    if r:
        p=Q.B.minor(H)
        I=sorted(p['rows'])
        K=p['cols']
        G=H[np.ix_(I,K)]
        det=J.determinant(G,P)
        x=Q.T.inverse(G)@Y[I]%P
        out.update(transformed_rows=I,new_pivot_indices=K,unit_in_listed_row_order=57032*det%P,
                   transformed_minor=G.tolist(),modular_coefficients=x.tolist(),
                   residual=(Y-H[:,K]@x)%P)
        out['residual']=out['residual'].tolist()
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    base,ad,carry,prior=fixed()
    assert ad['common_unit']==carry['carried_basis']['unit']==57032
    assert ad['panels'][0]['residual']==base['residual_after_old_witness']==[42020,63246,37910,45161]
    W=np.column_stack((-np.asarray(base['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    a0=np.asarray(carry['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    c0=np.asarray(base['corrected_old_kernel_offblock'],dtype=np.int64)
    assert not (W@np.vstack((a0,c0))%P).any()
    Z=M@W%P
    y=M@np.asarray(base['residual_after_old_witness'],dtype=np.int64)%P
    assert y.tolist()==[52836,26114,45161,63246] and J.determinant(M,P)
    widths=np.count_nonzero(Z,axis=1)
    assert widths.tolist()==[21,22,32,35]
    de={tuple(k):v for k,v in base['raw_cache']}
    ctrl=np.asarray(de[FIRST],dtype=np.int64)
    assert (Z@ctrl%P).tolist()==[0,0,0,0]
    barred={tuple(r['id']) for r in base['attempts']}
    assert len(barred)==47 and not barred.intersection({(F,'31110',1,j,'full') for j in range(4)})
    assert prior['fixed_seed']['id']==[F,'31110',1] and [r['S'] for r in prior['four_normalized_S_values']]==[4563,57340,9299,46283]
    # The first two packet-weighted directions are the bounded screen;
    # the other two are not silently set to zero for natural-row purposes.
    W2=Z[:2]
    use=np.flatnonzero(np.any(W2,axis=0))
    words,_=inputs()
    lut=[words[j+42] for j in use]
    d=Dual(lut,W2[:,use],lambda k:None,check_left=False)
    f,lo,hi,n=d.reader.high(*FIRST[:2])
    assert sha256(json.dumps(sorted(lo[1].items()),separators=(',',':')).encode()).hexdigest()==prior['fixed_seed']['literal_sparse_sha256']
    out=dict(schema='p05-d9-folded-panel76-left1-v1',parent=PANEL,natural_carry=CARRY,
             unit76=57032,prime=P,old_47_not_replayed=True,transformation=M.tolist(),
             reduced_basis_supports=widths.tolist(),transformed_target=y.tolist(),
             candidate_axis='two_form 31110 full quadric left 1',archived_right0_actual_chart_zero=True,
             completed_axes=[],selected_directions=[0,1],untested_directions=[2,3],
             natural_subminor_not_inferred=True,preserved_natural_rows=list(range(76)),fused_progress={})
    cc=None
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if cc:out.update(charged=cc.used,operation_meter=cc.note())
        u=a.out.with_suffix('.tmp');u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    save()
    try:
        lit=Q.packets(f,True,lut)+Q.packets(f,False,lut)
        # Process one folded exterior direction at a time before the
        # shared polynomial reduction; eight resident forms are not needed.
        sq,src=compress((e for i,w in enumerate(W2[:,use]) for e in fold(lit,w,i)),
                        (3,1,1,1,0),emit=True,nrows=2)
        del lit
        cc=Budget(sum(sq['arithmetic_work']))
        pps=[[(0,w,w,dict(q),dict(e[j]),()) for w,q,e in src] for j in range(2)]
        uni=[]
        for w,q,e in src:
            u={}
            for ea in e:
                cc.meter('shared_mask_packet_union',len(ea))
                u.update((v,1) for v,c in ea)
            uni.append((0,w,w,dict(q),u,()))
        expected_other=[(F,'31100',0,j,'full') for j in range(3)]
        old_keys={tuple(k) for k in carry['carried_basis']['kernel_pivots']}
        alt_h=(3,1,1,0,0)
        alt_ext=[sum(weight_multiplicity(alt_h,w)*len(e[i]) for w,q,e in src) for i in range(2)]
        out.update(polynomial_compression=sq,alternative_sector_policy=dict(
                   sector='two_form 31100',new_ids=[k for k in expected_other if k not in old_keys|barred],
                   weighted_exterior_on_same_two_axes=alt_ext,
                   warning='packet proxy on common support, not a cap certificate'),
                   two_axis_policy='smallest two actual support sizes; no natural-row claim')
        pl=Q.FactoredPlan(f,(3,1,1,1,0),{p[2] for p in uni})
        g=graph(pl,uni)
        save()
        d0,m,ms=build_masks(f,pl,uni,g,cc,{})
        out['memoized_masks']=ms
        out['moves_before_fused']=cc.used
        save()
        dd,dots=multi_left(f,pl,pps,lo[1],g,d0,m,out['fused_progress'],cc)
        del d0,m
        pre=a.out.with_name(a.out.stem+'-dots.json')
        pre.write_text(json.dumps(dict(axis0=[(j,k,v) for (j,k),v in sorted(dd[0].items())],
                                       axis1=[(j,k,v) for (j,k),v in sorted(dd[1].items())]),
                                   sort_keys=True)+'\n')
        out['folded_dot_digest']=N.W.digest(pre)
        save()
        # A literal nonroot branch on each actual direction; zero packet
        # masks in a direction are just zero dots, not omitted tests.
        for i in range(2):
            chk=literal_check(f,pl,pps[i],lo[1],g[0],dd[i],
                              [j for j in dots[i] if pl.path[j][1]>=0],cc)
            assert chk.get('compared_nonzero') and chk['root_path']
            ax=dict(direction=i,literal_dots=chk)
            sv,z0=make_seeds(f,pl,g[0],dd[i],pps[i],Q.CAP-cc.used)
            cc.meter('shared_right_seed_assembly',z0['moves'])
            ax['seeds']=z0
            v,rr=right_reverse(f,pl,sv,cc)
            ax['right']=rr
            ns=n['copy_normalization']['unit_norms']
            assert ns==[13051,37000,47986,50510]
            vals=[]
            for j,r in enumerate(hi):
                cc.meter('native_right_highest_pairing',len(r))
                if i==0:
                    h=B.S.weyl(f,r)
                    cc.meter('literal_native_right_norm_entries',len(h))
                    assert projection_form(f,r,h)==ns[j]
                t=sum(v.get(m,0)*c for m,c in r.items())*pow(ns[j],-1,P)%P
                vals.append(t)
            assert vals[0]==0,('actual normalized R0 control',i,vals[0])
            ax.update(right0_control=vals[0],right_copy_ids=[(F,'31110',1,j,'full') for j in (1,2,3)],
                      normalized_projection=vals[1:],inverse_norms=[pow(k,-1,P) for k in ns])
            out['completed_axes'].append(ax)
            H=np.asarray([q['normalized_projection'] for q in out['completed_axes']],dtype=np.int64)
            if len(out['completed_axes']):
                out['transformed_screen']=project_combine(H,y[:len(H)])
            save()
        out['no_more_axes_launched']=True
    except ERRORS as exc:
        out['blocker']=repr(exc)
    save()


if __name__=='__main__':
    main()
