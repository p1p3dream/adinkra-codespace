#!/usr/bin/env python3
"""Continue the sealed Schur ledger by reads of the weighted top lift only."""
from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np

import p05_full32_metric_d9_genuine_chart_batch as B
from p05_full32_metric_b8_traceless_shapovalov import projection_form
from p05_full32_metric_d9_momentum_orbit_schur import fold

A,C,E,J,K,N,P,Q,S=B.A,B.C,B.E,B.J,B.K,B.N,B.P,B.Q,B.S
SEAL='3505957899b1ebb08463b8c042749f0b63cd5c5cd122ccb4b211f95973caff49'


def mix(vectors, coeff):
    out={}
    for v,c in zip(vectors,coeff,strict=True):
        if c:
            for k,x in v.items():
                Q.B.push(out,k,int(c)*x)
    return out


def control_norm(batch):
    _,_,_,n=batch.highest('symmetric_traceless','41000')
    path=Q.DOC/'p05_full32_metric_b8_traceless_weyl-20261203.json'
    c=A.load(path)['control']
    assert c['type']=='41000'
    assert c['archive_values']==[33147,26787]
    assert all(ch['right']['full_highest_norm']==62146 for ch in c['checks'])
    assert n['copy_normalization']['change_matrix']==[[1]]
    assert n['copy_normalization']['unit_pivots']==[62146]
    return dict(resolver=n,archived_witness_sha256=N.W.digest(path),
                captured_top_rows=c['rows'],archived_values=c['archive_values'],no_top_read=True)


def direct_packets(batch,typ,f):
    if typ not in batch.packet_cache:
        pp=E.packets(f,batch.words)
        assert sum(len(x[3])+len(x[4]) for x in pp)<=2_000_000
        batch.packet_cache[typ]=pp
    return batch.packet_cache[typ]


def scalar_control(batch,dv,up):
    # Both individual readouts already exist. Read only the combined
    # left highest on one nonzero quotient row, not either old column.
    i0,i1=2,4
    ids=[('scalar','22111',0),('scalar','22111',2)]
    w=(dv[ids[0]]*int(up[i0])+dv[ids[1]]*int(up[i1]))%P
    n=int(np.flatnonzero(w)[0])
    f,le,ri,norm=batch.highest('scalar','22111')
    assert len(ri)==2 and n<len(batch.words)
    pp=E.packets(f,[batch.words[n]])
    plan=Q.FactoredPlan(f,(2,2,1,1,1),{q[2] for q in pp})
    rhs,r=Q.scalar_right(f,plan,ri[0],pp,Q.CAP)
    le_mix=mix(le,[up[i0],up[i1]])
    z,l=C.compact_columns(f,plan,le_mix,pp,[rhs],1,Q.CAP-r['moves'])
    assert z==[[int(w[n])]]
    return dict(row=42+n,ids=ids,coefficients=up[[i0,i1]].tolist(),
                literal_values=[int(dv[k][n]) for k in ids],combined_value=z[0][0],
                right=r,left=l,normalization=norm)


def weighted_direct(batch,typ,name,items,done,save):
    f,le,ri,norm=batch.highest(typ,name)
    assert typ!='scalar'
    H=tuple(map(int,name))
    pp=direct_packets(batch,typ,f)
    plan=Q.FactoredPlan(f,H,{q[2] for q in pp})
    U=np.zeros((len(le),len(ri)),dtype=np.int64)
    for idx,(_,_,i,j),x in items:
        assert U[i,j]==0
        U[i,j]=x
    minor=Q.B.minor(U)
    li,rj=minor['rows'],minor['cols']
    ca=U[:,rj]
    cb=Q.T.inverse(U[np.ix_(li,rj)])@U[li]%P
    assert np.array_equal(ca@cb%P,U)
    form=K.P0.bivector_weyl if typ=='two_form' else B.weyl
    norms=[int(projection_form(f,r,form(f,r))) for r in ri]
    inv=[pow(x,-1,P) if x else 0 for x in norms]
    assert all(norms[j] for i,j in zip(*np.nonzero(U),strict=True))
    if typ=='weyl':
        old=A.load(Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json')
        assert norms==[old['right']['full_highest_norm']]
    cost=sum(q['moves'] for q in done)
    assert [q['factor'] for q in done]==list(range(len(done)))
    for row,k in enumerate(rj):
        if row<len(done):
            assert done[row]['A']==ca[:,row].tolist() and done[row]['B']==cb[row].tolist()
            continue
        left=mix(le,ca[:,row])
        right=mix(ri,[int(x)*y%P for x,y in zip(cb[row],inv,strict=True)])
        assert left and right
        rec=dict(factor=row,A=ca[:,row].tolist(),B=cb[row].tolist())
        try:
            rhs,rr=B.factored_read_right(f,plan,right,pp,Q.CAP-cost,normalization=1,weyl_form=form)
            cost+=rr['moves']
            vals,ll=C.compact_columns(f,plan,left,pp,[rhs],len(batch.words),Q.CAP-cost)
            cost+=ll['moves']
            rec.update(value=vals[0],right_moves=rr['moves'],left=ll,
                       right_peak=rr['peak'],moves=rr['moves']+ll['moves'])
            record=dict(type=typ,highest=name,items=items,normalization=norm,original_norms=norms,
                        factor_rank=len(rj),minor=minor,packets=len(pp),
                        factored_tree_sha256=plan.stats()['selected_word_tree_sha256'])
            done.append(rec)
            save(record,done)
        except RuntimeError as exc:
            return dict(stage='direct weighted descendants',type=typ,highest=name,factor=row,
                        completed_moves=cost,detail=str(exc),items=items,active_factor=rec)
    return None


def gauge_reads(batch,save):
    typ,name='symmetric_traceless','22100'
    f,le,ri,norm=batch.highest(typ,name)
    pp=Q.packets(f,True,words=batch.words)+Q.packets(f,False,words=batch.words)
    n0=len(pp)
    # Fold duplicate literal covectors within each row only. Share the
    # entire left traversal for both required right response copies.
    n=len(batch.words)
    pp=[q for k in range(n) for q in fold(pp,np.eye(n,dtype=np.int64)[k],k)]
    assert sum(len(x[3])+len(x[4]) for x in pp)<=2_000_000
    plan=Q.FactoredPlan(f,(2,2,1,0,0),{q[2] for q in pp})
    S.weyl=B.weyl
    rhs=[]
    cost=0
    ds=[]
    try:
        for j in (0,1):
            x,z=S.full_right(f,plan,ri[j],pp,Q.CAP-cost)
            cost+=z['moves']
            rhs.append(x)
            ds.append(z)
        vals,l=C.compact_columns(f,plan,le[0],pp,rhs,n,Q.CAP-cost)
        save(dict(ids=[B.GAUGES[6],B.GAUGES[8]],values=vals,
                  prior_packets=n0,folded_packets=len(pp),right=ds,left=l,
                  moves=cost+l['moves'],normalization=norm))
    except RuntimeError as exc:
        return dict(stage='shared 22100 gauge',detail=str(exc),completed_moves=cost,packets=len(pp))
    return None


def normalize_saved_gauge(q):
    # The archived Schur pivots 22100 (0,0) and (0,1) used raw
    # right highest vectors. Our shared read used the orthogonalized
    # vectors, divided by their own norms. Undo both operations.
    assert q['ids']==list(map(list,(B.GAUGES[6],B.GAUGES[8]))) or (
        q['ids']==[B.GAUGES[6],B.GAUGES[8]])
    proof=q['normalization']['copy_normalization']
    A0=np.asarray(proof['change_matrix'],dtype=np.int64)[:2,:2]
    dh=np.array(proof['unit_pivots'][:2],dtype=np.int64)
    dg=np.diag(np.asarray(proof['original_highest_copy_gram'],dtype=np.int64))[:2]
    assert np.array_equal(A0,[[1,0],[54601,1]]) and dh.tolist()==[52021,61215]
    assert dg.tolist()==[52021,60840]
    vals=np.array(q['values'],dtype=np.int64)
    assert [r['norm_inverse'] for r in q['right']]==[pow(int(t),-1,P) for t in dh]
    raw=(Q.T.inverse(A0)@(dh[:,None]*vals%P)%P * [ [pow(int(d),-1,P)] for d in dg ])%P
    assert np.array_equal(A0@(dg[:,None]*raw%P)%P,dh[:,None]*vals%P)
    q['archive_raw_values']=raw.tolist()
    q['archive_basis_change']=dict(orthogonal_from_raw=A0.tolist(),raw_norms=dg.tolist(),
                                  orthogonal_norms=dh.tolist(),read_mod_prime_only=True)
    return raw


def finish(out,y,gv):
    a=out['weighted_prefix_and_missing_sum']
    s=(y[42:56]-np.array(a,dtype=np.int64))%P
    piv=tuple(B.GAUGES)
    G=np.array([gv[k] for k in piv],dtype=np.int64).T
    U=G[:10]
    unit=J.determinant(U,P)
    assert unit*8949%P==50998
    w=Q.T.inverse(U)@s[:10]%P
    res=(s-G@w)%P
    assert not res[:10].any()
    h=gv[('scalar','22111',0,0,'radical')]
    v=(h-G@(Q.T.inverse(U)@h[:10]%P))%P
    assert v.tolist()==[0]*12+[48417,0]
    t=int(res[12])*pow(int(v[12]),-1,P)%P
    res53=(res-t*v)%P
    piv11=G.tolist()
    G53=np.column_stack((G,h))
    row=[*range(10),12]
    wg=Q.T.inverse(G53[row])@s[row]%P
    assert J.determinant(G53[row],P)*8949%P==11281
    assert np.array_equal(res53,(s-G53@wg)%P)
    out.update(gauge_square=U.tolist(),all_ten_gauges_on_block=piv11,
               after_top_lift=s.tolist(),gauge_coefficients=w.tolist(),
               residual_after_52=res.tolist(),pivot_53_reduced=v.tolist(),
               pivot_53_coefficient=t,gauge_coefficients_unreduced_11=wg.tolist(),
               residual_after_53=res53.tolist(),unfitted_block_rows=[52,53,55],
               modular_block_membership=(not res53.any()),full_104_membership_decided=False)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('old',type=Path)
    p.add_argument('target',type=Path)
    p.add_argument('direct',type=Path)
    p.add_argument('gauge',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--finish-from',type=Path,help='finish arithmetic from complete literal reads without any replay')
    a=p.parse_args()
    st=monotonic()
    assert N.W.digest(a.old)==SEAL and not a.out.exists()
    old,yt,dr,gr=map(A.load,(a.old,a.target,a.direct,a.gauge))
    for f,k in ((a.target,'target'),(a.direct,'direct'),(a.gauge,'gauge')):
        assert N.W.digest(f)==old[k+'_sha256']
    rows=gr['rows']
    assert dr['rows']==rows==list(range(42,56)) and dr['word_labels']==gr['word_labels']
    words=[tuple(w) for w in gr['word_labels']]
    dv={tuple(t['id']):np.array(t['values'],dtype=np.int64) for t in dr['reads'] if 'values' in t}
    gv={tuple(t['id']):np.array(t['values'],dtype=np.int64) for t in gr['reads'] if 'values' in t}
    y=np.array([r['raw_source_mod_prime'] for r in yt['targets']],dtype=np.int64)
    up=np.array(old['old_top_coefficients_mod_prime'],dtype=np.int64)
    ids=list(map(tuple,old['old_top_pivots']))
    todo=old['pending_top_residue_indices']
    assert todo==[i for i,k in enumerate(ids) if up[i] and k not in dv]
    prefix=sum(up[i]*dv[k] for i,k in enumerate(ids) if k in dv)%P
    assert np.array_equal((y[42:56]-prefix)%P,old['partial_after_top_subtraction_mod_prime'])
    if a.finish_from:
        out=A.load(a.finish_from)
        assert out['prior']==SEAL and out['resolved_modular_indices']==todo
        assert out['retained_exact_target_sha256']==N.W.digest(a.target)
        q=out['gauge_shared_read']
        for k,read in zip(q['ids'],normalize_saved_gauge(q),strict=True):
            gv[tuple(k)]=read
        finish(out,y,gv)
        out.update(arithmetic_source_checkpoint=N.W.digest(a.finish_from),
                   arithmetic_seconds=monotonic()-st,no_literal_read_replay=True)
        a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        return
    batch=B.Batch(words)
    out=dict(schema='p05-104-weighted-Schur-continuation-v1',prior=SEAL,prime=P,
             rows=rows,word_labels=words,old_top_ids=ids,old_top_coefficients=up.tolist(),
             old_gauge_ids=B.GAUGES,retained_exact_target_sha256=old['target_sha256'],
             missing_modular_indices=todo,zero_modular_coefficients_not_certified_exact_zero=[40],
             imported_prefix_weighted=prefix.tolist(),prefix_verified_without_reads=True,groups=[],
             normalization_control=control_norm(batch))
    def checkpoint():
        out['seconds']=monotonic()-st
        out['rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        t=a.out.with_suffix('.tmp')
        t.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        t.replace(a.out)
    checkpoint()
    out['independent_literal_sum']=scalar_control(batch,dv,up)
    checkpoint()
    groups=defaultdict(list)
    for i in todo:
        groups[ids[i][:2]].append((i,ids[i],int(up[i])))
    running=prefix.copy()
    out['weighted_prefix_and_missing_sum']=running.tolist()
    completed=[]
    for (typ,name),items in groups.items():
        ready=[]
        def save(record,done):
            if not ready:
                ready.append(record)
                out['groups'].append(record)
            record=ready[0]
            record['factors']=done
            checkpoint()
        try:
            failure=weighted_direct(batch,typ,name,items,[],save)
        except (AssertionError,RuntimeError,StopIteration,KeyError) as exc:
            failure=dict(stage='direct setup',type=typ,highest=name,items=items,detail=repr(exc))
        if failure:
            out['blocker']=failure
            checkpoint()
            print(failure,flush=True)
            return
        assert len(ready)==1
        g=ready[0]
        v=sum(np.array(r['value'],dtype=np.int64) for r in g['factors'])%P
        running=(running+v)%P
        completed.extend(t[0] for t in items)
        out['resolved_modular_indices']=completed
        out['weighted_prefix_and_missing_sum']=running.tolist()
        checkpoint()
        print(typ,name,g['factor_rank'],sum(r['moves'] for r in g['factors']),
              'done',len(completed),flush=True)
    assert completed==todo
    def save(s):
        raw=normalize_saved_gauge(s)
        out['gauge_shared_read']=s
        for k,v in zip(s['ids'],raw,strict=True):
            gv[k]=np.array(v,dtype=np.int64)
        checkpoint()
    failure=gauge_reads(batch,save)
    if failure:
        out['blocker']=failure
    else:
        finish(out,y,gv)
    checkpoint()
    print(out.get('blocker',{}),out.get('residual_after_53'),flush=True)


if __name__=='__main__':
    main()
