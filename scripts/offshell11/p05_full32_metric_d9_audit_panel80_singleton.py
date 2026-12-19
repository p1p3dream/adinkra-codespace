#!/usr/bin/env python3
"""Replay the literal singletons and the independent direct coefficient cosets."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel80_singleton_top import (
    A,N,P,Q,J,AUD,PANEL,CARRY,MATCH,PRE,SCREEN,CLOSE,PRIMARY,SECONDARY,CONTROL,U)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    v=p.parse_args()
    D=Q.DOC
    def d(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(t):return t.with_name(t.stem+'-ledger.json')
    seq=[d('panel80_finish_complement'),d('panel80_complete_matched'),d('panel80_matched'),
         d('panel80_missing_recovery'),d('panel80_candidate_screen'),lg(d('panel80_joint')),
         d('final80_direct').with_name(d('final80_direct').stem+'-carry.json')]
    assert tuple(map(N.W.digest,seq))==(CLOSE,PRE,MATCH,AUD,SCREEN,PANEL,CARRY)
    ar,cp,mx,rm,cs,old,carry=map(A.load,seq)
    sn,sp,sm,sr,ss=map(A.load,[lg(t) for t in seq[:5]])
    out=A.load(v.ledger)
    assert out['parent']==CLOSE and out['verified_panel']==AUD and out['carry']==CARRY
    assert all(N.W.digest(lg(t))==h['ledger'] for t,h in zip(seq[:3]+[seq[4]],[ar,cp,mx,cs],strict=True))
    assert N.W.digest(lg(seq[3]))==rm['recovery']
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    G=np.array(carry['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(rm['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(rm['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert J.determinant(G,P)*8949%P==27220 and not (W@np.vstack((G,K))%P).any()
    rho=np.array(rm['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==out['residual']
    raw={tuple(k):v[:] for k,v in old['raw_cache']}
    def slot(k):return raw.setdefault(k,[None]*42)
    for t in sr['new_kernel_cells']+ss['reads']:
        k=tuple(t['id']);i=t['row']-42
        assert slot(k)[i] is None
        slot(k)[i]=t['value']
    for i,t in sr['row_results'].items():
        for s in t['top_scalar']:
            assert slot(tuple(s['id']))[int(i)-42] is None
            slot(tuple(s['id']))[int(i)-42]=s['raw']
    good=[j for j,k in enumerate(top) if all(t is not None for t in slot(k))]
    bad=[j for j in range(42) if j not in good]
    assert len(good)==7 and len(bad)==35
    assert out['known_control']['literal_raw_suffix']==slot(CONTROL)[38:]
    assert out['known_control']['natural']==(W@np.array(slot(CONTROL))%P).tolist()==[0]*4
    # Recover each direct column using its saved full matrix-factor basis.
    fac={}
    for r in (sm,sp):
        for i,t in enumerate(r['trials']):
            for j,k in enumerate(t['factors']):
                fac[r['schema'],i,j]=(np.outer(k['A'],k['B'])%P,k['values'])
    for t in sn['frames']:
        h=t['highest']
        d0=len(t['matrix_basis'])//len(t['native_units'])
        for j,z in enumerate(t['measured']):
            i=z['key'][1]
            a=np.outer(np.eye(d0,dtype=np.int64)[i],z['key'][2])
            fac[sn['schema'],h,j]=(a,z['values'])
    direct={}
    for r in out['two_form_recoveries']:
        k=tuple(r['id']);la=k[1]
        M=np.array(r['matrix_basis'],dtype=np.int64)
        coeff=np.array(r['coefficients'],dtype=np.int64)
        B=[fac[tuple(t)] for t in r['coefficient_basis_keys']]
        assert M.tolist()==np.column_stack([m.reshape(-1) for m,_ in B]).tolist()
        minor=Q.B.minor(M)
        assert minor['rank']==M.shape[0]==M.shape[1] and minor['determinant']
        expect=np.zeros_like(B[0][0])
        expect[k[2:]]=1
        assert np.array_equal(M@coeff%P,expect.reshape(-1))
        z=sum((int(t)*np.array(values) for t,(_,values) in zip(coeff,B,strict=True) if t),
              start=np.zeros(42,dtype=np.int64))%P
        assert z.tolist()==r['raw'] and r['physical_two_form_reads']==0
        have=slot(k)
        assert sum(s is not None for s in have)==r['archived_cells_checked']
        assert all(v is None or a==v for a,v in zip(z,have,strict=True))
        direct[k]=dict(shape=la,basis_unit=minor['determinant'],archived_literal_cells=r['archived_cells_checked'])
        raw[k]=z.tolist()
    references={}
    for f in ('block','slices','shared'):
        d0=A.load(D/f'p05_full32_metric_b8_traceless_{f}-20261203.json')
        for t in d0['blocks']:
            references[t['weight']]=t
    native={}
    for a in out['frames']:
        h=a['highest']
        j=references[h]
        f=j.get('proof',j.get('highest'))
        n=a['normalization']
        assert n['E']==f['E']['output_sha256'] and n['R']==f['R']['output_sha256']
        assert n['copy_normalization']['unit_pivots']==a['native_right_norms'] and all(a['native_right_norms'])
        assert all(r['proof']['full_highest_norm']==a['native_right_norms'][r['copy']] for r in a['right'])
        native[h]=dict(right_units=a['native_right_norms'],left_highest_unit=f['E']['minor'],right_highest_unit=f['R']['minor'])
    for r in out['new_top_cells']:
        a=slot(tuple(r['id']));i=r['row']-42
        assert a[i] is None and r['charged']<=Q.CAP
        a[i]=r['value']
    coord=list(map(tuple,sm['archived_ids']))
    il={k:i for i,k in enumerate(coord)}
    v23=np.column_stack([np.array([next((c for k,c in t['terms'] if tuple(k)==ix0),0)
                                  for ix0 in coord],dtype=np.int64)
                            for t in sm['all_sparse_circuits']+sp['sparsified_complement']])
    H0=T[np.ix_(bad,[ix[k] for k in coord])]
    assert Q.B.minor(v23)['rank']==23 and not (H0@v23%P).any()
    closed=v23.copy()
    gains=[]
    good_reads=[]
    for a in out['attempts']:
        k=tuple(a['id']);t=tuple(a['singleton_top'])
        n=a['singleton_coefficient']
        assert any((k,t,n)==z for z in PRIMARY+SECONDARY)
        c=T[:,ix[k]]
        assert [(top[j],int(c[j])) for j in bad if c[j]]==[(t,n)]
        if 'natural' not in a:
            assert a['missing'];continue
        va=np.array(raw[k],dtype=np.int64)
        vb=sum((int(c[j])*np.asarray(raw[top[j]],dtype=np.int64) for j in good if c[j]),
               start=np.zeros(42,dtype=np.int64))
        vc=n*np.asarray(raw[t],dtype=np.int64)
        assert (W@va%P).tolist()==a['raw_projection']
        assert (W@vb%P).tolist()==a['available_top_projection']
        assert (W@vc%P).tolist()==a['singleton_projection']
        r0=(va-vb-vc)%P
        u=W@r0%P
        assert r0.tolist()==a['corrected'] and u.tolist()==a['natural'] and (U@u%P).tolist()==a['transformed']
        good_reads.append(dict(id=k,singleton=t,coefficient=n,raw=a['raw_projection'],
                               correction=a['singleton_projection'],natural=u.tolist()))
        if not u.any():closed=np.column_stack((closed,np.eye(len(coord),dtype=np.int64)[il[k]]))
        if a.get('independent_gain'):gains.append(u)
    span=Q.B.minor(closed)
    assert span['rank']==closed.shape[1]
    C=np.column_stack(gains) if gains else np.zeros((4,0),dtype=np.int64)
    assert C.tolist()==out['natural_gain_columns'] and C.shape[1]==out['gain_rank']
    aug=Q.B.minor(np.column_stack((C,rho)))['rank']
    assert aug==out['augmented_rank']
    out0=dict(schema='p05-d9-panel80-singleton-top-audit-v1',ledger=N.W.digest(v.ledger),parent=CLOSE,
        prime=P,unit80=27220,residual=rho.tolist(),old_42_top_unit=8949,
        complete_singleton_reads=good_reads,actual_natural_rank=C.shape[1],augmented_rank=aug,
        new_top_cells=len(out['new_top_cells']),new_two_form_contractions=0,from_saved_factor_basis=[dict(id=k,**v) for k,v in direct.items()],
        literal_panel_control_verified=True,normalized_frames=native,known_zero_coefficient_dimension=span['rank'],
        known_zero_coefficient_basis_minor=span['determinant'],unread_coefficient_dimensions=len(coord)-span['rank'],
        blockers=out['blockers'],largest_transaction=max((r['charged'] for r in out['new_top_cells']),default=0),
        panel_passed=out['panel_passed_by_unit'])
    print(json.dumps(out0,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
