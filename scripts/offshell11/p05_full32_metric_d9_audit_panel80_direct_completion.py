#!/usr/bin/env python3
"""Replay the scheduled direct-column quotient and the weighted singleton inferences."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel80_direct_completion import (
    A,N,P,Q,J,AUD,PANEL,CARRY,MATCH,PRE,SCREEN,CLOSE,SINGLE,U,ORDER,PRIMARY,SECONDARY)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('ledger',type=Path)
    ap.add_argument('--carry-out',type=Path)
    v=ap.parse_args()
    D=Q.DOC
    def d(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    p=[d(s) for s in ('panel80_singleton_top','panel80_finish_complement','panel80_complete_matched',
                      'panel80_matched','panel80_missing_recovery','panel80_candidate_screen')]
    p += [lg(d('panel80_joint')),d('final80_direct').with_name(d('final80_direct').stem+'-carry.json')]
    assert tuple(map(N.W.digest,p))==(SINGLE,CLOSE,PRE,MATCH,AUD,SCREEN,PANEL,CARRY)
    sin,kfin,sc,mx,ra,cs,old,ca=map(A.load,p)
    assert [N.W.digest(lg(t)) for t in p[:6]]==[a['ledger'] for a in (sin,kfin,sc,mx)]+[ra['recovery'],cs['ledger']]
    si,kf,sp,mp,re,cs0=map(A.load,map(lg,p[:6]))
    out=A.load(v.ledger)
    assert out['parent']==SINGLE and out['carry']==CARRY
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    keys=list(map(tuple,mp['archived_ids']))
    ki={k:i for i,k in enumerate(keys)}
    coeff=T[:,[ix[k] for k in keys]]
    bad=[tops.index(tuple(k)) for k in mp['missing_top_ids']]
    U0=coeff[bad]
    assert U0.tolist()==mp['unread_top_matrix']
    assert Q.B.minor(U0)['rank']==33
    q0=[ki[k] for k,t,n in PRIMARY+SECONDARY]
    P0=U0[:,q0+ORDER]
    assert Q.B.minor(P0)==out['unavailable_rank_certificate']
    assert Q.B.minor(P0)['determinant']
    G=np.array(ca['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(ra['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(ra['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(ra['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==out['residual']
    raw={tuple(k):a[:] for k,a in old['raw_cache']}
    def z(k):return raw.setdefault(k,[None]*42)
    def put(k,j,v,strict=False):
        t=z(k);p=j-42
        if t[p] is not None:
            assert not strict and t[p]==v
        else:t[p]=int(v)
    for t in re['new_kernel_cells']+cs0['reads']+si['new_top_cells']:put(tuple(t['id']),t['row'],t['value'],True)
    for j,r in re['row_results'].items():
        for v0 in r['top_scalar']:put(tuple(v0['id']),int(j),v0['raw'],True)
    for c in si['two_form_recoveries']:
        for j,a in enumerate(c['raw'],42):put(tuple(c['id']),j,a)
    known={i for i,k in enumerate(tops) if all(a is not None for a in z(k))}
    assert len(known)==13
    for j,s in enumerate(out['schedule']):
        i=ORDER[j]
        assert s['index']==i and tuple(s['id'])==keys[i] and s['new_u_rank']==7+j
        assert Q.B.minor(P0[:,:7+j])['rank']==7+j
        new=[k for k in np.flatnonzero(coeff[:,i]) if k not in known]
        assert len(new)==(2 if j==26 else 1)
        assert [tops[k] for k in new]==list(map(tuple,s['new_top_ids']))
        assert [int(coeff[k,i]) for k in new]==s['new_top_coefficients']
        known.update(new)
    fac={}
    for src in (mp,sp):
        for j,r in enumerate(src['trials']):
            for f,w in enumerate(r['factors']):
                fac[src['schema'],j,f]=(np.outer(w['A'],w['B'])%P,w['values'])
    for r in kf['frames']:
        h=r['highest'];dim=len(r['matrix_basis'])//len(r['native_units'])
        for j,v0 in enumerate(r['measured']):
            _,i,b=v0['key']
            fac[kf['schema'],h,j]=(np.outer(np.eye(dim,dtype=np.int64)[i],b)%P,v0['values'])
    for r in out['raw_syntheses']:
        k=tuple(r['id']);a=[fac[tuple(j)] for j in r['basis']]
        S=np.column_stack([v.reshape(-1) for v,_ in a])
        t=np.array(r['coefficients'],dtype=np.int64)
        expected=np.zeros_like(a[0][0]);expected[k[2:]]=1
        assert S.tolist()==r['basis_matrices'] and np.array_equal(S@t%P,expected.reshape(-1))
        y=sum((int(x)*np.array(v0,dtype=np.int64) for x,(_,v0) in zip(t,a,strict=True) if x),
               start=np.zeros(42,dtype=np.int64))%P
        assert y.tolist()==r['raw']
        for j,v0 in enumerate(y,42):put(k,j,v0)
    for r in out['literal_cells']:
        assert r['charged']<=Q.CAP
        put(tuple(r['id']),r['row'],r['value'],True)
    eq={}
    for i,b in re['row_results'].items():
        for f in b['top_groups']:
            k=f['type'],f['highest']
            for t in f['factors']:
                terms={(*k,u,v):int(a)*int(b)%P for u,a in enumerate(t['A']) for v,b in enumerate(t['B']) if a*b%P}
                eq[int(i),k,t['factor']]=(terms,t['value'][0])
    for r in out['inferred_from_weighted_groups']:
        j=r['row'];k=tuple(r['id'])
        c=r['coefficient']
        terms,rhs=eq[j,tuple(r['group']),r['factor']]
        assert rhs==r['known_rhs'] and terms[k]==c and c
        ds={tuple(a):(b,c) for a,b,c in r['known_terms']}
        assert set(ds)==set(terms)-{k}
        assert all(terms[k0]==b and z(k0)[j-42]==c0 for k0,(b,c0) in ds.items())
        x=(rhs-sum(a*b for a,b in ds.values()))*pow(c,-1,P)%P
        assert x==r['value']
        put(k,j,x,True)
    nrm={}
    for f in out['frames']:
        k=f['type'],f['highest']
        n=f['norm_units']
        assert all(v for v in n)
        assert all(n[r['right']]==r['proof']['full_highest_norm'] for r in f['right'])
        nrm[k]='verified'
        assert all(r['charged']<=Q.CAP for r in f['left'])
    trial=[]
    gg=[]
    independent=[]
    tested=set()
    for r in out['attempts']:
        k=tuple(r['id']);j=r['index']
        assert k==keys[j] and j in ORDER and j not in tested
        tested.add(j)
        a=np.array(z(k),dtype=np.int64)
        assert a.tolist()==r['raw'] and (W@a%P).tolist()==r['raw_projection']
        c=coeff[:,j]
        assert [(tops[i],int(c[i])) for i in np.flatnonzero(c)]==[(tuple(t),u) for t,u in r['top_terms']]
        for i in np.flatnonzero(c):a=(a-int(c[i])*np.array(z(tops[i]),dtype=np.int64))%P
        q=W@a%P
        assert a.tolist()==r['corrected'] and q.tolist()==r['natural'] and (U@q%P).tolist()==r['transformed']
        trial.append(dict(index=j,id=k,natural=q.tolist()))
        if Q.B.minor(np.column_stack(gg+[q]))['rank']>len(gg):
            assert r['independent_gain']
            gg.append(q)
            independent.append((k,a))
    A0=np.column_stack(gg) if gg else np.zeros((4,0),dtype=np.int64)
    assert A0.tolist()==out['natural_gain_matrix'] and len(gg)==out['gain_rank']
    assert sorted(tested)==out['tested_indices'] and set(tested).union(out['unfinished_indices'])==set(ORDER)
    aug=Q.B.minor(np.column_stack((A0,rho)))['rank']
    assert aug==out['augmented_rank']
    answer=dict(schema='p05-d9-panel80-direct-completion-audit-v1',ledger=N.W.digest(v.ledger),parent=SINGLE,
            prior_natural_unit80=27220,prime=P,prior_coefficient_zero_dimension=29,
            rank_increasing_schedule_minor=out['unavailable_rank_certificate'],actual_direct_reads=trial,
            tested_indices=sorted(tested),unfinished_indices=out['unfinished_indices'],
            missing_top_cells=out['outstanding_top_cells'],normalized_frames=len(nrm),
            gain_rank=len(gg),augmented_rank=aug,actual_residual=rho.tolist(),saved_raw_syntheses=len(out['raw_syntheses']),
            inferred_weighted_top_cells=len(out['inferred_from_weighted_groups']),
            recovered_literal_cells=len(out['literal_cells']),max_transaction=max(t['charged'] for t in out['literal_cells']),
            old_top_unit=8949,blockers=out['blockers'],panel_passed_by_unit=out['panel_passed_by_unit'])
    if not gg and len(tested)==27:
        assert out['all_56_archived_direct_two_form_vanish_mod_prime']
        answer.update(all_56_archived_direct_two_form_vanish_mod_prime=True,
                      next_distinct_scalar_preflight=out['distinct_scalar_preflight'])
    if out['panel_passed_by_unit']:
        m=np.array(out['carried_basis']['corrected_kernel_square'],dtype=np.int64)
        assert J.determinant(m,P)*8949%P==out['combined_unit']==out['carried_basis']['unit']
        assert out['all_new_rows_substituted']
        answer['natural_unit84']=out['combined_unit']
    if len(gg)==1 and gg[0][0]:
        k,new=independent[0]
        s=int(gg[0][0])
        scale=int(rho[0])*pow(s,-1,P)%P
        M81=np.column_stack((np.vstack((G,K[:1])),new[:39]))
        unit=J.determinant(M81,P)*8949%P
        assert out['natural_subminor']==dict(rows=[80],unit=unit,det=s,ids=[list(k)])
        dk=(-Q.T.inverse(G)@new[:38]*scale)%P
        delta=np.r_[dk,scale]
        assert np.array_equal(M81@delta%P,np.r_[np.zeros(38,dtype=np.int64),rho[0]])
        prior=ca['carried_basis']
        pk=list(map(tuple,prior['kernel_pivots']))+[k]
        tc=np.array([T[:,ix[j]] if len(j)<5 else np.zeros(42,dtype=np.int64) for j in pk],dtype=np.int64).T
        c0=np.r_[prior['kernel_coefficients'],0]
        b0=np.array(prior['btop'],dtype=np.int64)
        t0=tc@delta%P
        b1=(b0-t0)%P
        c1=(c0+delta)%P
        assert np.array_equal((b0+tc@c0)%P,(b1+tc@c1)%P)
        raw_delta=sum((int(a)*np.asarray(z(k0)[38:],dtype=np.int64) for k0,a in zip(pk,delta,strict=True) if a),
                      start=np.zeros(4,dtype=np.int64))
        raw_delta-=sum((int(a)*np.asarray(z(k0)[38:],dtype=np.int64) for k0,a in zip(tops,t0,strict=True) if a),
                       start=np.zeros(4,dtype=np.int64))
        assert np.array_equal(raw_delta%P,gg[0]*scale%P)
        rem=(rho-raw_delta)%P
        assert rem[0]==0
        answer.update(natural_unit81=unit,natural_rows_0_to_80_verified=True,chosen_pivot=k,
                      chosen_natural_projection=gg[0].tolist(),pivot_row_coefficient=scale,
                      residual_rows_81_to_83=rem[1:].tolist())
        if v.carry_out:
            out81=dict(schema='p05-d9-materialized-81-v1',parent_proof=N.W.digest(v.ledger),
                       chart_sha256=out['chart_sha256'],target_sha256=out['target_sha256'],stop=81,
                       panel_passed_by_unit=True,verified_rows=list(range(81)),
                       residual_on_rows_81_to_83=rem[1:].tolist(),
                       carried_basis=dict(unit=unit,corrected_kernel_square=M81.tolist(),kernel_pivots=pk,
                           kernel_coefficients=c1.tolist(),btop=b1.tolist(),raw_cache=list(raw.items())))
            v.carry_out.write_text(json.dumps(out81,sort_keys=True,indent=2)+'\n')
            answer['carry81_sha256']=N.W.digest(v.carry_out)
    print(json.dumps(answer,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
