#!/usr/bin/env python3
"""Replay exact coefficient and chart arithmetic for the completed modular kernel."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel80_finish_complement import A,N,P,Q,J,AUD,PANEL,CARRY,MATCH,PRE,QUAD,U


def key(v):
    return tuple(tuple(a) if isinstance(a,list) else a for a in v)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    x=p.parse_args()
    D=Q.DOC
    def doc(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    pr=doc('panel80_complete_matched');m=doc('panel80_matched');rc=doc('panel80_missing_recovery')
    panel=lg(doc('panel80_joint'));car=doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')
    assert tuple(map(N.W.digest,(pr,m,rc,panel,car)))==(PRE,MATCH,AUD,PANEL,CARRY)
    b0,b1,b2,b3,b4,r=map(A.load,(pr,m,rc,panel,car,x.ledger))
    assert r['previous']==PRE and r['previous_ledger']==b0['ledger'] and r['parent']==AUD and r['carry']==CARRY
    assert (N.W.digest(lg(pr)),N.W.digest(lg(m)),N.W.digest(lg(rc)))==(b0['ledger'],b1['ledger'],b2['recovery'])
    cp,mp,rcp=map(A.load,(lg(pr),lg(m),lg(rc)))
    assert len(cp['trials'])+len(mp['trials'])==9
    assert all(t['natural']==[0]*4 for t in mp['trials'])
    assert all(t['projected_natural']==[0]*4 for t in cp['trials'])
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[i] for i in ip]
    keys=list(map(tuple,mp['archived_ids']))
    iy={k:j for j,k in enumerate(keys)}
    good=[tops.index(tuple(k)) for k in mp['available_top_ids']]
    bad=[tops.index(tuple(k)) for k in mp['missing_top_ids']]
    Tc=T[:,[ix[k] for k in keys]]
    U0=Tc[bad]
    assert U0.tolist()==mp['unread_top_matrix'] and Q.B.minor(U0)['rank']==33
    def col(t):
        v=np.zeros(56,dtype=np.int64)
        for k,c in t:v[iy[tuple(k)]]=c
        return v
    D23=np.column_stack([col(t['terms']) for t in mp['all_sparse_circuits']+cp['sparsified_complement']])
    mi=Q.B.minor(D23)
    assert mi==b0['completion_minor'] and mi['rank']==23 and mi['determinant']==48381
    assert J.determinant(D23[np.ix_(mi['rows'],mi['cols'])],P)==48381 and not (U0@D23%P).any()
    G=np.array(b4['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(b2['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(b2['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(b2['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==r['residual']
    raw={tuple(k):v[:] for k,v in b3['raw_cache']}
    for x0 in rcp['new_kernel_cells']:
        a0=raw.setdefault(tuple(x0['id']),[None]*42)
        q=x0['row']-42
        assert a0[q] is None
        a0[q]=x0['value']
    for j,a0 in rcp['row_results'].items():
        for x0 in a0['top_scalar']:
            q0=raw[tuple(x0['id'])]
            i=int(j)-42
            assert q0[i] is None
            q0[i]=x0['raw']
    saved={}
    coef={}
    for old in (mp,cp):
        for j,ti in enumerate(old['trials']):
            for k,f in enumerate(ti['factors']):
                z=('archived',old['schema'],j,k)
                saved[z]=f['values']
                coef[z]=np.outer(f['A'],f['B'])%P
    norms={}
    for d0 in ('continue','promote'):
        x0=A.load(D/f'p05_full32_metric_b8_two_form_{d0}-20261203.json')
        norms.update({z['weight']:z for z in x0['blocks']})
    frame_summary={}
    max_tx=0
    for f in r['frames']:
        h=f['highest']
        normal=f['normalization']
        pi=norms[h]
        n=f['native_units']
        assert pi['normalization']['unit_norms']==n and all(n)
        assert normal['E']==pi['highest']['left']['output_sha256'] and normal['R']==pi['highest']['right']['output_sha256']
        matrix=np.array(f['matrix_basis'],dtype=np.int64)
        ks=list(map(key,f['matrix_basis_keys']))
        assert Q.B.minor(matrix)['rank']==len(ks)
        for i,k in enumerate(ks):
            if k[0]=='archived':
                v=coef[k].reshape(-1)
            else:
                assert k[0]==h
                d=len(matrix)//len(n)
                v=np.outer(np.eye(d,dtype=np.int64)[k[1]],k[2]).reshape(-1)
                coef[k]=v.reshape(d,len(n))
            assert np.array_equal(v,matrix[:,i])
        for t in f['measured']:
            k=key(t['key'])
            assert k in ks and k not in saved
            saved[k]=t['values']
        m0={key(v['key']):v['proof'] for v in f['right_metadata']}
        for t in f.get('left_transactions',[]):
            proof=t['proof']
            ck=list(map(key,t['keys']))
            assert all(k0[0]==h and k0[1]==t['left'] for k0 in ck)
            assert all(m0[k]['full_highest_norm']==1 and k in saved for k in ck)
            cnt=f['prep']+sum(m0[k]['moves'] for k in ck)+proof['moves']+proof['dot_terms']
            assert cnt==t['charged']<=Q.CAP and proof['dot_terms']<=f['abstract_dot_work_bound']
            max_tx=max(max_tx,cnt)
        frame_summary[h]=dict(archived_basis_factors=f['used_archived_factor_count'],fresh_basis_factors=len(f['measured']),
            shared_left_groups=f['shared_left_groups'])
    done=[]
    gains=[]
    unfinished=[]
    for t in r['candidates']:
        j=t['index']
        v=col(t['terms'])
        assert np.array_equal(v,D23[:,8+j]) and not (U0@v%P).any()
        w=Tc@v%P
        sub=[(tops[i],int(w[i])) for i in good if w[i]]
        assert sub==[(tuple(k),v) for k,v in t['top']]
        if 'natural' not in t:
            unfinished.append(j)
            continue
        raw0=np.zeros(42,dtype=np.int64)
        expected=sorted({k[1] for k,c in t['terms']})
        assert sorted(t['parts'])==expected
        for h,items in t['parts'].items():
            for z,c in items:
                k=key(z)
                raw0=(raw0+c*np.asarray(saved[k],dtype=np.int64))%P
            ks=[key(k) for k,_ in items]
            shapes={coef[k].shape for k in ks}
            assert len(shapes)==1
            shape=next(iter(shapes))
            a=np.zeros(shape,dtype=np.int64)
            for k,c in t['terms']:
                if k[1]==h:a[k[2],k[3]]=c
            assert np.array_equal(sum((int(c)*coef[key(k)] for k,c in items),start=np.zeros_like(a))%P,a)
        assert raw0.tolist()==t['raw']
        for k,w0 in sub:raw0=(raw0-w0*np.asarray(raw[k],dtype=np.int64))%P
        z=W@raw0%P
        assert raw0.tolist()==t['corrected'] and z.tolist()==t['natural'] and (U@z%P).tolist()==t['transformed']
        done.append(dict(index=j,natural=z.tolist()))
        if t.get('independent_gain'):gains.append((j,z))
    assert [t['index'] for t in done]==r['finished_indices'] and unfinished==r['unfinished_indices']
    out=dict(schema='p05-d9-panel80-finish-complement-audit-v1',ledger=N.W.digest(x.ledger),
        previous=PRE,natural_unit80=27220,prime=P,coefficient_kernel_dim=23,coefficient_basis_minor=48381,
        prior_nine_zero_reads_preserved=True,new_complement_reads=done,unfinished_indices=unfinished,
        frame_reuse=frame_summary,largest_matched_transaction=max_tx,residual=rho.tolist(),failed_groups=r['failed_groups'])
    if not unfinished and not gains:
        assert r['full_coefficient_kernel_vanishes_mod_prime']
        assert all(z['natural']==[0]*4 for z in done)
        out['full_direct_reduction_kills_kernel_at_good_prime']=True
    if 'full_quadric' in r:
        q=r['full_quadric']
        assert tuple(q['id'])==QUAD and not unfinished and not gains
        q5=dict(id=QUAD,blocker=q.get('blocker'),new_literal_cells=len(q.get('reads',[])))
        if 'natural' in q:
            vals=raw.get(QUAD,[None]*42)[:]
            assert 2658*q['proof']['norm_inverse']%P==1
            for t in q['reads']:
                j=t['row']-42
                assert vals[j] is None and t['charged']<=Q.CAP
                vals[j]=t['value']
            assert vals==q['raw']
            u=W@np.asarray(vals,dtype=np.int64)%P
            assert u.tolist()==q['natural'] and (U@u%P).tolist()==q['transformed']
            q5.update(natural=u.tolist(),most_expensive_cell=max(t['charged'] for t in q['reads']))
            if u.any():gains.append(('full_quadric',u))
        out['full_quadric']=q5
    H=np.column_stack([v for _,v in gains]) if gains else np.zeros((4,0),dtype=np.int64)
    assert H.tolist()==r['natural_gain_matrix'] and len(gains)==r['gain_rank']
    aug=Q.B.minor(np.column_stack((H,rho)))['rank']
    assert aug==r['augmented_rank']
    out.update(gain_rank=len(gains),augmented_rank=aug,panel_passed_by_unit=r['panel_passed_by_unit'])
    if gains:
        m=Q.B.minor(H)
        I=sorted(m['rows'])
        de=J.determinant(H[np.ix_(I,m['cols'])],P)
        assert de
        assert r['verified_natural_subminor']['unit']==27220*de%P
        out['verified_natural_subminor']=r['verified_natural_subminor']
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
