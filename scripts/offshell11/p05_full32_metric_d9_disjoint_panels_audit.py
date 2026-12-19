#!/usr/bin/env python3
"""Replay the fixed-coordinate carries from saved literal and grouped reads."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A, J, N, P, Q, maps, TARGET, SEAL


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('parent','certificate56','ledger56','target','out'):
        p.add_argument(k,type=Path)
    p.add_argument('panels',nargs='+',type=Path)
    p.add_argument('--initial-row59-ledger',type=Path)
    p.add_argument('--initial-row59-audit',type=Path)
    p.add_argument('--initial-materialized64',type=Path)
    p.add_argument('--initial-materialized64-audit',type=Path)
    p.add_argument('--initial-materialized68',type=Path)
    p.add_argument('--initial-materialized68-audit',type=Path)
    p.add_argument('--initial-materialized72',type=Path)
    p.add_argument('--initial-materialized72-audit',type=Path)
    p.add_argument('--initial-materialized76',type=Path)
    p.add_argument('--initial-materialized76-audit',type=Path)
    u=p.parse_args()
    assert N.W.digest(u.target)==TARGET
    seed,top_solution,_=maps(u.parent,u.certificate56,u.ledger56)
    y=np.array([r['raw_source_mod_prime'] for r in A.load(u.target)['targets']],dtype=np.int64)
    ids,ip,Tc,_=N.top_system()
    ti=[ids[i] for i in ip]
    idx={k:i for i,k in enumerate(ids)}
    tau=lambda k: Tc[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    pref=56
    parent=SEAL
    if u.initial_materialized76 or u.initial_materialized76_audit:
        assert u.initial_materialized76 and u.initial_materialized76_audit
        assert not (u.initial_materialized72 or u.initial_materialized72_audit or
                    u.initial_materialized68 or u.initial_materialized68_audit or
                    u.initial_materialized64 or u.initial_materialized64_audit or
                    u.initial_row59_ledger or u.initial_row59_audit)
        q0,q1=map(A.load,(u.initial_materialized76,u.initial_materialized76_audit))
        parent=N.W.digest(u.initial_materialized76)
        assert q1['materialized']==parent and q1['natural_76'] and q1['target_sha256']==TARGET
        assert q0['stop']==76 and q0['panel_passed_by_unit']
        seed=q0['carried_basis']
        assert seed['unit']==q1['unit']==57032
        pref=76
    if u.initial_materialized72 or u.initial_materialized72_audit:
        assert u.initial_materialized72 and u.initial_materialized72_audit
        assert not (u.initial_materialized68 or u.initial_materialized68_audit or
                    u.initial_materialized64 or u.initial_materialized64_audit or
                    u.initial_row59_ledger or u.initial_row59_audit)
        q0,q1=map(A.load,(u.initial_materialized72,u.initial_materialized72_audit))
        parent=N.W.digest(u.initial_materialized72)
        assert q1['materialized']==parent and q1['natural_72'] and q1['target_sha256']==TARGET
        assert q0['stop']==72 and q0['panel_passed_by_unit']
        seed=q0['carried_basis']
        assert seed['unit']==q1['unit']==61020
        pref=72
    if u.initial_materialized68 or u.initial_materialized68_audit:
        assert u.initial_materialized68 and u.initial_materialized68_audit
        assert not (u.initial_materialized64 or u.initial_materialized64_audit or
                    u.initial_row59_ledger or u.initial_row59_audit)
        q0,q1=map(A.load,(u.initial_materialized68,u.initial_materialized68_audit))
        parent=N.W.digest(u.initial_materialized68)
        assert q1['materialized']==parent and q1['materialized_68'] and q1['target_sha256']==TARGET
        assert q0['stop']==68 and q0['panel_passed_by_unit']
        seed=q0['carried_basis']
        assert seed['unit']==q1['unit']==35187
        pref=68
    if u.initial_materialized64 or u.initial_materialized64_audit:
        assert u.initial_materialized64 and u.initial_materialized64_audit
        assert not (u.initial_row59_ledger or u.initial_row59_audit)
        q0,q1=map(A.load,(u.initial_materialized64,u.initial_materialized64_audit))
        parent=N.W.digest(u.initial_materialized64)
        assert q1['materialized']==parent and q1['materialized_64'] and q1['target_sha256']==TARGET
        assert q0['stop']==64 and q0['panel_passed_by_unit']
        seed=q0['carried_basis']
        assert seed['unit']==q1['unit']==55197
        pref=64
    if u.initial_row59_ledger or u.initial_row59_audit:
        assert u.initial_row59_ledger and u.initial_row59_audit
        q0,q1=map(A.load,(u.initial_row59_ledger,u.initial_row59_audit))
        parent=N.W.digest(u.initial_row59_ledger)
        assert q1['ledger']==parent and q1['common_exact_prefix']==60 and q1['exact_target_sha256']==TARGET
        assert q0['stop']==60 and q0['panel_passed_by_unit']
        seed=q0['carried_basis']
        assert seed['unit']==q1['unit']==13524
        pref=60
    audit=[]
    for path in u.panels:
        s=A.load(path)
        assert s['parent']==parent and s['target_sha256']==TARGET and s['start']==pref
        assert s['old_unit']==seed['unit']
        p=s['start']
        q=s['stop']
        n=q-p
        raw={tuple(k):v for k,v in s['raw_cache']}
        pk=list(map(tuple,s['old_kernel_pivots']))
        assert pk==list(map(tuple,seed['kernel_pivots']))
        G=np.asarray(seed['corrected_kernel_square'],dtype=np.int64)
        assert J.determinant(G,P)*8949%P==seed['unit']
        ks=set()
        counted_literal_moves=0
        for r in s['literal_reads']:
            assert len(r['rows'])==len(r['values'])
            key=tuple(r['id'])
            for j,c in zip(r['rows'],r['values'],strict=True):
                assert (key,j) not in ks and raw[key][j-42]==c
                ks.add((key,j))
            if 'total_block_moves' in r['proof']:
                assert r['proof']['total_block_moves']<=Q.CAP
                if 'exterior_moves' in r['proof']:
                    counted_literal_moves+=r['proof']['exterior_moves']+r['proof']['right_moves']
                elif 'route' in r['proof']:
                    counted_literal_moves+=r['proof']['total_block_moves']
            if r['proof'].get('route')=='single shared right and four disjoint exterior duals':
                z=r['proof']
                assert [c['row'] for c in z['checkpoints']]==r['rows']
                assert [c['left1'] for c in z['checkpoints']]==r['values']
                assert z['largest_transaction_moves']<=Q.CAP
                assert all(c['metered_cap']==z['right_moves_counted_once']+c['transpose']['moves']
                           for c in z['checkpoints'])
                assert z['exterior_moves_total']==sum(c['transpose']['moves'] for c in z['checkpoints'])
                counted_literal_moves+=z['right_moves_counted_once']+z['exterior_moves_total']
            if r['proof'].get('route')=='disjoint panel dual with shared right':
                z=r['proof']
                assert z['right']['moves']+z['transpose']['moves']==z['total_block_moves']<=Q.CAP
                assert pow(z['orthogonal_norm'],-1,P)==z['right']['norm_inverse']
                j=key[3]
                p0=z['normalization']['copy_normalization']
                norm=np.diag(np.asarray(p0['original_highest_copy_gram'],dtype=np.int64))
                assert z['raw_norm']==norm[j]
                v=z['unrestored']
                if z['orthogonal']:
                    A0=np.asarray(p0['change_matrix'],dtype=np.int64)
                    lo=np.asarray([raw[(*key[:3],i,'full')][r['rows'][0]-42] for i in range(j)],dtype=np.int64)
                    assert lo.tolist()==z['lower_raw_values']
                    v=(z['orthogonal_norm']*v-int(A0[j,:j]@(norm[:j]*lo%P)))%P
                    v=v*pow(z['raw_norm'],-1,P)%P
                assert [v]==r['values']
                counted_literal_moves+=z['counted_right_moves']+z['transpose']['moves']
            if r['proof'].get('route')=='orthogonal-copy carry with committed raw copy 0':
                z=r['proof']
                mat=z['normalization']['copy_normalization']
                v0=np.array([raw[(*key[:3],0,'full')][j-42] for j in r['rows']],dtype=np.int64)
                assert v0.tolist()==z['raw_copy0']
                assert z['right']['moves']+z['left']['moves']==z['total_block_moves']
                inv0=Q.T.inverse(np.asarray(mat['change_matrix'],dtype=np.int64))
                assert inv0[1].tolist()==[32761,1]
                n0,n1=mat['original_highest_copy_gram'][0][0],mat['original_highest_copy_gram'][1][1]
                v1=(mat['unit_pivots'][1]*np.asarray(z['orthogonal_value'],dtype=np.int64)
                    +32761*n0*v0)*pow(n1,-1,P)%P
                assert v1.tolist()==r['values']
            if r['proof'].get('route')=='orthogonal-copy carry with committed lower raw copies':
                z=r['proof']
                mat=z['normalization']['copy_normalization']
                j=key[3]
                v0=np.array([[raw[(*key[:3],i,'full')][t-42] for t in r['rows']] for i in range(j)],
                            dtype=np.int64)
                assert v0.tolist()==z['lower_raw_values']
                assert z['right']['moves']+z['left']['moves']==z['total_block_moves']
                ca=np.asarray(mat['change_matrix'],dtype=np.int64)
                norm=np.diag(np.asarray(mat['original_highest_copy_gram'],dtype=np.int64))
                v1=(mat['unit_pivots'][j]*np.asarray(z['orthogonal_value'],dtype=np.int64)
                    -ca[j,:j]@(norm[:j,None]*v0%P))*pow(int(norm[j]),-1,P)%P
                assert v1.tolist()==r['values']
        record=dict(rows=list(range(p,q)),ledger=N.W.digest(path),literal_cells=len(ks),
                    seconds=s['seconds'],rss_bytes=s['rss_bytes'],rank_lower=p,
                    counted_literal_moves=counted_literal_moves)
        if s.get('earlier_measured_blockers'):
            record['earlier_measured_blockers']=s['earlier_measured_blockers']
        audit.append(record)
        if 'residual_after_old_witness' not in s:
            assert not s['panel_passed_by_unit']
            record.update(blocker=s['blocker'],complete_residual=False)
            break
        def rd(key,begin,end):
            v=np.array(raw[key][begin-42:end-42],dtype=np.int64)
            assert len(v)==end-begin
            return v
        def corrected(key,begin,end):
            v=rd(key,begin,end)
            for i in np.flatnonzero(tau(key)):
                v=(v-int(tau(key)[i])*rd(ti[i],begin,end))%P
            return v
        old_witness=np.zeros(n,dtype=np.int64)
        for k,c in zip(pk,seed['kernel_coefficients'],strict=True):
            if c:
                old_witness=(old_witness+c*rd(k,p,q))%P
        coefficients=np.array(seed['btop'],dtype=np.int64)
        checked=[]
        for j,c in enumerate(coefficients):
            if c and ti[j][0]=='scalar':
                old_witness=(old_witness+int(c)*rd(ti[j],p,q))%P
                checked.append(j)
        for group in s['weighted_groups']:
            f=group['factors']
            A0=np.array([t['A'] for t in f],dtype=np.int64).T
            B0=np.array([t['B'] for t in f],dtype=np.int64)
            b=np.zeros((A0.shape[0],B0.shape[1]),dtype=np.int64)
            for j,key,c in group['items']:
                assert ti[j]==tuple(key) and c==coefficients[j] and j not in checked
                checked.append(j)
                b[key[2],key[3]]=c
            assert np.array_equal(A0@B0%P,b)
            assert sum(v['moves'] for v in f)<=Q.CAP
            old_witness=(old_witness+sum(np.asarray(v['value'],dtype=np.int64) for v in f))%P
        assert sorted(checked)==list(np.flatnonzero(coefficients))
        residual=(y[p:q]-old_witness)%P
        assert old_witness.tolist()==s['old_witness_values'] and residual.tolist()==s['residual_after_old_witness']
        if 'corrected_old_kernel_offblock' not in s:
            assert not s['panel_passed_by_unit']
            record.update(blocker=s['blocker'],complete_residual=True,residual=residual.tolist(),
                          complete_old_offblock=False)
            break
        K0=np.asarray([corrected(k,p,q) for k in pk],dtype=np.int64).T
        L=K0@Q.T.inverse(G)%P
        assert K0.tolist()==s['corrected_old_kernel_offblock'] and L.tolist()==s['old_row_elimination']
        piv=[]
        for r in s['attempts']:
            if 'blocker' in r:
                continue
            key=tuple(r['id'])
            c0,c1=corrected(key,42,p),corrected(key,p,q)
            h=(c1-L@c0)%P
            assert c0.tolist()==r['corrected_prefix'] and c1.tolist()==r['corrected_new']
            assert h.tolist()==r['projected']
            M=np.asarray([z['projected'] for z in piv]+[r['projected']],dtype=np.int64).T
            grow=Q.B.minor(M)['rank']>len(piv)
            assert bool(r.get('gains_minor'))==grow
            if grow:piv.append(r)
        H=np.asarray([r['projected'] for r in piv],dtype=np.int64).reshape(-1,n).T
        rank=len(piv)
        rank_aug=Q.B.minor(np.column_stack((H,residual)))['rank']
        stops=[r for r in s['attempts'] if 'blocker' in r]
        record.update(complete_residual=True,residual=residual.tolist(),quotient_rank=rank,
                      augmented_quotient_rank=rank_aug,rank_lower=p+rank,blocked_attempts=stops,
                      gain_ids=[r['id'] for r in piv])
        if not s['panel_passed_by_unit']:
            assert rank<n
            minor=Q.B.minor(H) if rank else dict(rows=[],determinant=1)
            rows=sorted(minor['rows'])
            gain_unit=J.determinant(H[rows],P) if rank else 1
            aug=np.column_stack((H,residual))
            augunits=[(p+j, J.determinant(aug[[*rows,j]],P)*seed['unit']%P)
                       for j in range(n) if j not in rows]
            record.update(blocker=s['blocker'],capacities_in_selected_projection_only=True,
                          compatible_row_subset=[p+j for j in rows],
                          subset_unit=seed['unit']*gain_unit%P,
                          scoped_augmented_units=augunits)
            if rank:
                # Promote the independent row subset only, preserving
                # the still-open complement without claiming a panel fit.
                x=Q.T.inverse(H[rows])@residual[rows]%P
                d=(residual-H@x)%P
                assert not (d[rows]).any()
                E=np.asarray([r['corrected_prefix'] for r in piv],dtype=np.int64).T
                F=np.asarray([r['corrected_new'] for r in piv],dtype=np.int64).T
                J0=np.block([[G,E],[K0[rows],F[rows]]])
                unit=J.determinant(J0,P)*8949%P
                assert unit==record['subset_unit']
                c=np.concatenate(((np.asarray(seed['kernel_coefficients'],dtype=np.int64)
                                   -Q.T.inverse(G)@E%P@x)%P,x))
                ks1=pk+[tuple(r['id']) for r in piv]
                b1=(top_solution-sum((v*tau(k) for v,k in zip(c,ks1,strict=True)),
                                    start=np.zeros(42,dtype=np.int64)))%P
                record.update(subset_coefficients_mod_prime=x.tolist(),
                              residual_after_subset_lift=d.tolist(),
                              subset_raw_top_coefficients_mod_prime=b1.tolist(),
                              subset_kernel_coefficients_mod_prime=c.tolist(),subset_kernel_pivots=ks1,
                              subset_corrected_kernel_square=J0.tolist(),
                              subset_row_ids=[*range(p),*[p+j for j in rows]])
                lead=0
                while lead in rows:lead+=1
                if lead:
                    # The leading rows can be carried separately even if
                    # another independent row lies beyond an unresolved gap.
                    rc=Q.B.minor(H[:lead])['cols']
                    assert len(rc)==lead
                    H1=H[:lead,rc]
                    x1=Q.T.inverse(H1)@residual[:lead]%P
                    E1,F1=E[:,rc],F[:lead,rc]
                    J1=np.block([[G,E1],[K0[:lead],F1]])
                    v=np.concatenate(((np.asarray(seed['kernel_coefficients'],dtype=np.int64)
                                      -Q.T.inverse(G)@E1%P@x1)%P,x1))
                    ks2=pk+[tuple(piv[j]['id']) for j in rc]
                    b2=(top_solution-sum((w*tau(k) for w,k in zip(v,ks2,strict=True)),
                                         start=np.zeros(42,dtype=np.int64)))%P
                    unit1=J.determinant(J1,P)*8949%P
                    assert unit1==seed['unit']*J.determinant(H1,P)%P
                    pref=p+lead
                    record['passed_through']=pref-1
                    seed=dict(btop=b2.tolist(),kernel_coefficients=v.tolist(),
                              corrected_kernel_square=J1.tolist(),kernel_pivots=ks2,
                              unit=unit1,raw_cache=s['raw_cache'])
                    record['compatible_prefix_carry']=seed
            break
        assert rank==n
        x=np.asarray(s['panel_coefficients_mod_prime'],dtype=np.int64)
        assert np.array_equal(H@x%P,residual)
        E=np.asarray([r['corrected_prefix'] for r in piv],dtype=np.int64).T
        F=np.asarray([r['corrected_new'] for r in piv],dtype=np.int64).T
        J0=np.block([[G,E],[K0,F]])
        c1=(np.asarray(seed['kernel_coefficients'],dtype=np.int64)-Q.T.inverse(G)@E%P@x)%P
        c=np.concatenate((c1,x))
        carried=s['carried_basis']
        ks1=pk+[tuple(r['id']) for r in piv]
        b1=(top_solution-sum((v*tau(k) for v,k in zip(c,ks1,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
        assert np.array_equal(b1,carried['btop']) and c.tolist()==carried['kernel_coefficients']
        assert ks1==list(map(tuple,carried['kernel_pivots']))
        unit=J.determinant(J0,P)*8949%P
        assert J0.tolist()==carried['corrected_kernel_square']
        assert unit==carried['unit']==s['combined_unit']==seed['unit']*J.determinant(H,P)%P
        delta=np.zeros(n,dtype=np.int64)
        for v,k in zip(b1-coefficients,ti,strict=True):
            if v:
                delta=(delta+int(v)*rd(k,p,q))%P
        for v,z,k in zip(c1,seed['kernel_coefficients'],pk,strict=True):
            if int(v)!=z:
                delta=(delta+(int(v)-z)*rd(k,p,q))%P
        for v,k in zip(x,ks1[len(pk):],strict=True):
            if v:
                delta=(delta+int(v)*rd(k,p,q))%P
        assert np.array_equal((old_witness+delta)%P,y[p:q])
        record.update(all_rows_verified=True,unit=unit,passed_through=q-1)
        pref=q
        parent=N.W.digest(path)
        seed=carried
    out=dict(schema='p05-genuine-fixed-disjoint-panels-audit-v1',base=SEAL,panels=audit,
             cumulative_passed_rows=pref,common_unit=seed['unit'],
             maximum_certified_row_count=max([r['rank_lower'] for r in audit]+[pref]),
             full_chart_membership=(pref==104),exact_target_sha256=TARGET,no_source_or_top_replay=True)
    u.out.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
