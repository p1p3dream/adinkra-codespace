#!/usr/bin/env python3
"""Audit the completed natural-axis candidate screen without chart contractions."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_screen_panel80 import A,N,P,Q,J,AUD,PANEL,CARRY,TARGET,S,T,U,inputs


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('result',type=Path)
    args=ap.parse_args()
    d=Q.DOC
    a=d/'p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203.json'
    l=d/'p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203-ledger.json'
    c=d/'p05_full32_metric_d9_genuine_final80_direct-20261203-carry.json'
    p=d/'p05_full32_metric_d9_genuine_panel80_joint-20261203-ledger.json'
    assert tuple(map(N.W.digest,(a,c,p)))==(AUD,CARRY,PANEL)
    h,b,z,r=map(A.load,(a,p,c,args.result))
    assert r['parent']==AUD and r['target_sha256']==TARGET
    assert (r['start'],r['stop'],r['old_unit'])==(80,84,27220)
    assert N.W.digest(l)==h['recovery']
    sr=A.load(l)
    G=np.asarray(z['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(h['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.asarray(h['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.asarray(h['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==r['residual']
    ids,ip,tt,_=N.top_system()
    idx={k:i for i,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    raw={tuple(k):v[:] for k,v in b['raw_cache']}
    def put(k,j,x):
        v=raw.setdefault(tuple(k),[None]*42)
        assert v[j-42] is None
        v[j-42]=x
    for q in sr['new_kernel_cells']:
        put(q['id'],q['row'],q['value'])
    for i,q in sr['row_results'].items():
        for x in q['top_scalar']:
            put(x['id'],int(i),x['raw'])
    for q in r['reads']:
        assert q['transaction_moves']<=Q.CAP
        put(q['id'],q['row'],q['value'])
    rows=[]
    checks=set()
    H=np.zeros((4,0),dtype=np.int64)
    wins=[]
    for v in r['attempts']:
        key=tuple(v['id'])
        assert key not in checks
        checks.add(key)
        f=np.asarray(raw[key],dtype=np.int64)
        assert f.tolist()==v['raw_values']
        t=tt[:,idx[key]] if len(key)<5 else np.zeros(42,dtype=np.int64)
        c0=[(top[j],int(t[j]),(W@np.asarray(raw[top[j]],dtype=np.int64)%P).tolist())
                 for j in np.flatnonzero(t)]
        assert json.loads(json.dumps(c0))==v['projected_top_terms']
        new=(W@f)%P
        assert new.tolist()==v['raw_natural']
        for j in np.flatnonzero(t):
            f=(f-int(t[j])*np.asarray(raw[top[j]],dtype=np.int64))%P
        assert f.tolist()==v['corrected_values']
        q=W@f%P
        assert q.tolist()==v['natural'] and (U@q%P).tolist()==v['transformed']
        rank=Q.B.minor(np.column_stack((H,q)))['rank']
        assert v['gain']==(rank>H.shape[1])
        if v['gain']:
            H=np.column_stack((H,q))
            wins.append(key)
        rows.append(q)
    assert r['gain_ids']==list(map(list,wins))
    C=np.asarray(rows,dtype=np.int64).T
    rk=Q.B.minor(C)['rank']
    aug=Q.B.minor(np.column_stack((C,rho)))['rank']
    assert rk==H.shape[1]==r['gain_rank_mod_prime'] and aug==r['target_augmented_rank_mod_prime']
    sig=Q.B.minor(np.column_stack((C,rho)))
    out=dict(schema='p05-d9-panel80-candidate-audit-v1',parent=AUD,ledger=N.W.digest(args.result),prime=P,
        retained_unit80=27220,residual=rho.tolist(),new_literal_cells=len(r['reads']),complete_candidates=len(checks),
        direct_scalar_21111_copy1=next(q['natural'] for q in r['attempts'] if tuple(q['id'])==S),
        complete_direct_traceless=sum(k[0]==T and len(k)==4 for k in checks),
        complete_normalized_gauges=sum(len(k)==5 for k in checks),candidate_rank=rk,augmented_rank=aug,
        independent_natural_gain_ids=wins,independent_natural_gain_matrix=H.tolist(),
        untested_ids=r['untested_ids'],remaining_blockers=r.get('blockers',[]),bounded_scope=True,
        selected_span_augmented_minors=(rho*27220%P).tolist(),augmented_pivot=sig,
        panel_passed_by_unit=r['panel_passed_by_unit'],unfilled_direction_count=4-rk)
    if rk==4:
        ca=r['carried_basis']
        M=np.array(ca['corrected_kernel_square'],dtype=np.int64)
        de=J.determinant(H,P)
        u=27220*de%P
        assert u==J.determinant(M,P)*8949%P==r['combined_unit']==ca['unit']
        assert (H@np.array(r['panel_coefficients_mod_prime'],dtype=np.int64)%P).tolist()==rho.tolist()
        assert r['all_new_rows_substituted']
        out.update(unit84=u,panel_unit=de,common_verified_natural_rows=list(range(84)))
    else:
        assert not r['panel_passed_by_unit']
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
