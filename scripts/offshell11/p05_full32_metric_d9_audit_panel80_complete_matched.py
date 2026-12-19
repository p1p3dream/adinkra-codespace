#!/usr/bin/env python3
"""Audit the end of the sparse matched screen and its coefficient complement."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel80_complete_matched import A,N,P,Q,J,AUD,PANEL,CARRY,MATCH,U


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    x=p.parse_args()
    d=Q.DOC
    def doc(s):return d/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(t):return t.with_name(t.stem+'-ledger.json')
    a=doc('panel80_matched')
    b=doc('panel80_missing_recovery')
    o=lg(doc('panel80_joint'))
    assert tuple(map(N.W.digest,(a,b,o)))==(MATCH,AUD,PANEL)
    x0,x1,x2,r=map(A.load,(a,b,o,x.ledger))
    assert N.W.digest(lg(a))==r['prior_ledger']==x0['ledger']
    old,rest=map(A.load,(lg(a),lg(b)))
    assert N.W.digest(lg(b))==x1['recovery']
    assert r['previous']==MATCH and r['parent']==AUD and r['carry']==CARRY
    assert old['completed_trials']==5 and old['gain_rank']==0
    keys=list(map(tuple,old['archived_ids']))
    ki={k:i for i,k in enumerate(keys)}
    ids,ip,TT,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[i] for i in ip]
    good=[tops.index(tuple(k)) for k in old['available_top_ids']]
    bad=[tops.index(tuple(k)) for k in old['missing_top_ids']]
    TT=TT[:,[ix[k] for k in keys]]
    U0=TT[bad]
    assert U0.tolist()==old['unread_top_matrix']
    assert Q.B.minor(U0)['rank']==33 and not (U0@np.asarray(old['matrix_kernel_basis'],dtype=np.int64)%P).any()
    def dense(terms):
        a=np.zeros(56,dtype=np.int64)
        for k,v in terms:
            assert not a[ki[tuple(k)]]
            a[ki[tuple(k)]]=v
        return a
    B8=np.column_stack([dense(q['terms']) for q in old['all_sparse_circuits']])
    assert not (U0@B8%P).any() and Q.B.minor(B8)['rank']==8
    carry=doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')
    assert N.W.digest(carry)==CARRY
    c0=A.load(carry)
    g=np.array(c0['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    k=np.array(x1['corrected_old_kernel_offblock'],dtype=np.int64)
    ell=np.array(x1['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-ell,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((g,k))%P).any() and J.determinant(g,P)*8949%P==27220
    rho=np.asarray(x1['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==r['residual']
    raw={tuple(k):a[:] for k,a in x2['raw_cache']}
    for i,row in rest['row_results'].items():
        for z in row['top_scalar']:
            t=tuple(z['id']);j=int(i)-42
            raw[t][j]=z['raw']
    refs={}
    for q in old['trials']:
        for f in q['factors']:
            p0=next(a for a in f['A'] if a)
            k=(f['highest'],tuple(v*pow(p0,-1,P)%P for v in f['A']),tuple(v*p0%P for v in f['B']))
            refs[k]=f['values']
    highest={}
    for n in ('continue','promote'):
        a=A.load(d/f'p05_full32_metric_b8_two_form_{n}-20261203.json')
        highest.update({t['weight']:t for t in a['blocks']})
    bindings={}
    for t in r['frame_preflights']:
        h=t['highest']
        q=highest[h]
        n=t['normalization']
        assert q['normalization']==n['copy_normalization'] and all(t['unit_norms'])
        s={a:q['highest'][a] for a in ('left','right')}
        assert [s[a]['output_sha256'] for a in ('left','right')]==[n['E'],n['R']]
        assert all(z['minor'] for z in s.values())
        bindings[h]=dict(left_highest_unit=s['left']['minor'],right_highest_unit=s['right']['minor'],
                         norms=t['unit_norms'])
    Y=[]
    gains=[]
    reused=0
    for h in r['trials']:
        label=h['index']
        coeff=dense(h['terms'])
        assert not (U0@coeff%P).any()
        if isinstance(label,int):
            assert label in (5,6,7) and np.array_equal(coeff,B8[:,label])
        else:
            assert label=='complement-0' and coeff.tolist()==r['sparsified_complement'][0]['coefficient_column']
        tau=TT@coeff%P
        sub=[(tops[j],int(tau[j])) for j in good if tau[j]]
        assert sub==[(tuple(k),c) for k,c in h['top']]
        if 'projected_natural' not in h:
            assert r['blocker']
            continue
        mats={}
        z=np.zeros(42,dtype=np.int64)
        for f in h['factors']:
            lab=f['highest']; v=f['values']
            k=(lab,tuple(f['A']),tuple(f['B']))
            if 'reused_from_old_trial' in f:
                assert refs[k]==v
                reused+=1
            else:
                assert f['native_norms']==bindings[lab]['norms']
                assert f['right']['full_highest_norm']==1
            t=np.outer(f['A'],f['B'])
            mats[lab]=(mats.get(lab,np.zeros_like(t))+t)%P
            z=(z+v)%P
        expect={lab:np.zeros_like(t) for lab,t in mats.items()}
        for (_,lab,i,j),v in h['terms']:
            expect[lab][i,j]=v
        assert all(np.array_equal(expect[k],v) for k,v in mats.items())
        assert z.tolist()==h['raw']
        v=z.copy()
        for k,c in sub:v=(v-c*np.array(raw[k],dtype=np.int64))%P
        proj=W@v%P
        assert v.tolist()==h['corrected'] and proj.tolist()==h['projected_natural']
        assert (U@proj%P).tolist()==h['transformed']
        Y.append(dict(index=label,natural=proj.tolist()))
        if Q.B.minor(np.column_stack([t[1] for t in gains]+[proj]))['rank']>len(gains):
            assert h['independent_gain']
            gains.append((label,proj))
        else:assert not h.get('independent_gain')
    H=np.column_stack([x[1] for x in gains]) if gains else np.zeros((4,0),dtype=np.int64)
    assert r['gain_rank']==len(gains) and r['completed_new_trials']==len(Y)
    assert r['augmented_rank']==Q.B.minor(np.column_stack((H,rho)))['rank']
    out=dict(schema='p05-d9-panel80-complete-matched-audit-v1',ledger=N.W.digest(x.ledger),
             matched_parent=MATCH,prime=P,prior_natural_unit=27220,unread_top_rank=33,coefficient_kernel_dimension=23,
             completed_reads=Y,old_completed_matched_trials=5,trial_gain_rank=len(gains),
             trial_augmented_rank=r['augmented_rank'],normalization_units=bindings,reused_saved_factor_vectors=reused,
             actual_residual=rho.tolist(),blocker=r.get('blocker'),full_quadric_not_launched=True)
    st=r['shared_left_transactions']
    assert all(t['max_transaction']<=Q.CAP for t in st)
    # For shared forward dots, even charging the full weighted exterior
    # proxy as dot work bounds the actual transaction below the old cap.
    upper=max(t['max_transaction']+old['weight_profiles'][t['highest']][0] for t in st)
    assert upper<=Q.CAP
    out.update(max_transaction=max(t['max_transaction'] for t in st),
               max_with_conservative_dot_bound=upper,
               truly_shared_left_groups=[(t['highest'],t['right_count']) for t in st if t['right_count']>1])
    if 'sparsified_complement' in r:
        R=np.column_stack([dense(t['terms']) for t in r['sparsified_complement']])
        assert R.shape==(56,15) and not (U0@R%P).any()
        Z=np.column_stack((B8,R))
        cert=Q.B.minor(Z)
        assert cert['rank']==23 and cert['determinant']!=0
        out.update(coefficient_complement_dimension=15,completion_minor=cert,
                   sparse_vs_quadric_cost=r['sparse_vs_quadric_cost'],
                   eight_sparse_vanish_mod_prime=True,
                   untouched_coefficient_complement=15-int(any(x['index']=='complement-0' for x in Y)))
    if gains:
        cert=Q.B.minor(H)
        I=sorted(cert['rows'])
        de=J.determinant(H[np.ix_(I,cert['cols'])],P)
        assert de
        out['natural_gain_minor']=dict(rows=[80+j for j in I],unit=27220*de%P)
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
