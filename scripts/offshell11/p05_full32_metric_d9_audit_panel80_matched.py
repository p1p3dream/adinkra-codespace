#!/usr/bin/env python3
"""Audit matched coefficient cancellation, literal combinations, and units."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel80_matched import A,N,P,Q,J,AUD,PANEL,CARRY,SCREEN,U


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('ledger',type=Path)
    x=ap.parse_args()
    d=Q.DOC
    def p(s):return d/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    o=A.load(x.ledger)
    r0=p('panel80_missing_recovery'); old=lg(p('panel80_joint')); before=p('panel80_candidate_screen')
    assert (N.W.digest(r0),N.W.digest(old),N.W.digest(before))==(AUD,PANEL,SCREEN)
    r=A.load(r0)
    assert o['parent']==AUD and o['previous']==SCREEN and o['carry']==CARRY
    re=A.load(lg(r0)); assert N.W.digest(lg(r0))==r['recovery']
    ids,ip,T,_=N.top_system()
    tops=[ids[i] for i in ip]
    ixt={k:i for i,k in enumerate(tops)}
    ix={k:i for i,k in enumerate(ids)}
    L=np.array(r['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    rho=np.array(r['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==o['residual']
    raw={tuple(k):v[:] for k,v in A.load(old)['raw_cache']}
    for j,a in re['row_results'].items():
        for t in a['top_scalar']:
            raw[tuple(t['id'])][int(j)-42]=t['raw']
    good=[j for j,k in enumerate(tops) if all(v is not None for v in raw.get(k,[None]*42))]
    bad=[j for j in range(42) if j not in good]
    assert [tops[j] for j in good]==list(map(tuple,o['available_top_ids']))
    assert [tops[j] for j in bad]==list(map(tuple,o['missing_top_ids']))
    keys=[k for i,k in enumerate(ids) if k[0] in ('two_form','weyl') and i not in ip]
    assert keys==list(map(tuple,o['archived_ids'])) and len(keys)==56
    M=T[np.ix_(bad,[ix[k] for k in keys])]
    basis=np.array(o['matrix_kernel_basis'],dtype=np.int64)
    mm=Q.B.minor(M)
    assert M.tolist()==o['unread_top_matrix'] and mm['rank']==o['matrix_rank']==33
    assert basis.shape==(56,23) and not (M@basis%P).any() and Q.B.minor(basis)['rank']==23
    assert J.determinant(M[np.ix_(mm['rows'],mm['cols'])],P)==mm['determinant']
    tc={tuple(k):int(v) for k,v in o['historic_match']['terms']}
    old_tau=sum((T[:,ix[k]]*v for k,v in tc.items()),start=np.zeros(42,dtype=np.int64))%P
    assert not old_tau[bad].any()
    assert [(tops[j],int(old_tau[j])) for j in np.flatnonzero(old_tau)]==[
           (tuple(k),v) for k,v in o['historic_match']['available_subtractions']]

    by={}
    for f in ('continue','promote'):
        a=A.load(d/f'p05_full32_metric_b8_two_form_{f}-20261203.json')
        for b in a['blocks']:
            by[b['weight']]=b
    archives={}
    for b in o['frame_preflights']:
        name=b['highest']
        s=by[name]['highest']
        gr=b['normalization']
        assert s['left']['output_sha256']==gr['E'] and s['right']['output_sha256']==gr['R']
        units=b['unit_norms']
        assert units==by[name]['normalization']['unit_norms'] and len(units)
        unit_mem={h:{f:a[f] for f in ('input_sha256','output_sha256','minor')}
                  for h,a in (('left',s['left']),('right',s['right']))}
        assert all(z['minor']%P for z in unit_mem.values()) and all(k%P for k in units)
        archives[name]=dict(highest_system_units=unit_mem,contravariant_norm_units=units)
    ki={k:i for i,k in enumerate(keys)}
    picked=np.zeros((56,0),dtype=np.int64)
    win=[]
    complete=[]
    factor_units=[]
    max_move=0
    for rr in o['trials']:
        it=rr['index']
        t=[(tuple(k),v) for k,v in rr['terms']]
        g=np.zeros(56,dtype=np.int64)
        for k,v in t:g[ki[k]]=v
        assert not (M@g%P).any()
        C=np.column_stack((picked,g))
        assert Q.B.minor(C)['rank']==C.shape[1]
        picked=C
        v=T[:,[ix[k] for k in keys]]@g%P
        act=[(tops[j],int(v[j])) for j in np.flatnonzero(v)]
        assert act==[(tuple(k),c) for k,c in rr['available_top_correction']]
        terms={}
        for k,a in t:terms.setdefault(k[1],[]).append((k[2],k[3],a))
        out={}
        z=np.zeros(42,dtype=np.int64)
        for h,f in enumerate(rr['factors']):
            name=f['highest']
            a0,b0=f['A'],f['B']
            t0=out.setdefault(name,np.zeros((len(a0),len(b0)),dtype=np.int64))
            t0+=np.outer(a0,b0)
            z=(z+f['values'])%P
            assert f['unit_norms']==archives[name]['contravariant_norm_units']
            assert f['right']['full_highest_norm']==1
            assert f['max_transaction']<=Q.CAP
            max_move=max(max_move,f['max_transaction'])
        if 'natural' in rr:
            assert set(out)==set(terms)
            for lab,mat in out.items():
                exact=np.zeros_like(mat)
                for i,j,c in terms[lab]:
                    exact[i,j]=c
                assert np.array_equal(mat%P,exact)
                rank=Q.B.minor(exact)
                assert rank['determinant']
                factor_units.append(dict(trial=it,highest=lab,minor=rank))
            assert z.tolist()==rr['raw']
            y=z.copy()
            for k,c in act:y=(y-c*np.array(raw[k],dtype=np.int64))%P
            q=W@y%P
            assert y.tolist()==rr['corrected'] and q.tolist()==rr['natural'] and (U@q%P).tolist()==rr['transformed']
            complete.append(dict(index=it,natural=q.tolist(),transformed=(U@q%P).tolist()))
            if Q.B.minor(np.column_stack(win+[q]))['rank']>len(win):
                assert rr['independent_gain']
                win.append(q)
            else:assert not rr.get('independent_gain')
        else:
            assert 'blocker' in rr
    H=np.column_stack(win) if win else np.zeros((4,0),dtype=np.int64)
    augmented=Q.B.minor(np.column_stack((H,rho)))['rank']
    assert H.tolist()==o['natural_gain_matrix']
    assert len(complete)==o['completed_trials'] and len(win)==o['gain_rank'] and augmented==o['augmented_rank']
    ans=dict(schema='p05-d9-panel80-matched-audit-v1',ledger=N.W.digest(x.ledger),prime=P,
             top_cancellation_matrix_shape=list(M.shape),top_cancellation_rank_unit=mm,
             top_cancellation_kernel_dimension=23,coordinate_top_pivots_omitted=o['coordinate_top_columns_omitted'],
             available_top_count=len(good),prior_match_rechecked=True,
             normalization_units=archives,rank_factor_units=factor_units,
             top_schur_denominator_residue=8949,prior_carry_unit=27220,matched_quotients=complete,
             actual_residual=rho.tolist(),candidate_rank=len(win),augmented_rank=augmented,
             max_transaction=max_move,blockers=[x['blocker'] for x in o['trials'] if 'blocker' in x],
             cancellation_modular_only=True,scope='tested matched directions only',
             next_full_quadric_preflight=o.get('next_full_quadric_preflight'))
    if len(win)==4:
        M0=np.asarray(o['natural_bottom_square'],dtype=np.int64)
        assert J.determinant(M0,P)*8949%P==o['unit84']==27220*J.determinant(H,P)%P
        ans['unit84']=o['unit84']
    print(json.dumps(ans,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
