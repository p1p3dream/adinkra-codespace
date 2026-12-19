#!/usr/bin/env python3
"""Verify the literal 64-row carry from archived and newly computed cells."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_materialize_64 import A,J,N,P,Q,SEAL,PANEL,UNIT64,FOLD,TARGET


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('carry62','panel62','audit64','fold64','target','materialized','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    for f,h in ((a.carry62,SEAL),(a.panel62,PANEL),(a.audit64,UNIT64),(a.fold64,FOLD),(a.target,TARGET)):
        assert N.W.digest(f)==h
    c0,p0,u,fd,s=map(A.load,(a.carry62,a.panel62,a.audit64,a.fold64,a.materialized))
    st=c0['panels'][-1]
    cols=list(map(tuple,fd['pivots']))
    raw={tuple(k):v for k,v in p0['raw_cache']}
    rv={tuple(k):v for k,v in s['raw_snapshot']}
    oldrows=st['subset_row_ids'][42:]
    a0=st['subset_unit']
    U=np.asarray(st['subset_corrected_kernel_square'],dtype=np.int64)
    assert J.determinant(U,P)*8949%P==a0==36376
    assert s['target_sha256']==TARGET and s['folded_certificate']==UNIT64
    assert s['start']==62 and s['stop']==64
    recorded=set()
    total=[]
    for v in s['new_prefix_reads']:
        k=tuple(v['id'])
        assert k in cols and all(r in oldrows for r in v['rows'])
        for r,n in zip(v['rows'],v['values'],strict=True):
            assert raw.get(k,[None]*22)[r-42] is None and (k,r) not in recorded
            assert rv[k][r-42]==n
            recorded.add((k,r))
        d=v['proof']
        m=d['total_block_moves']
        assert m<=Q.CAP
        if d.get('route')=='orthogonal-copy carry with committed lower raw copies':
            n=d['normalization']['copy_normalization']
            j=k[3]
            diag=np.diag(np.asarray(n['original_highest_copy_gram'],dtype=np.int64))
            ca=np.asarray(n['change_matrix'],dtype=np.int64)
            lo=np.array([[raw[(*k[:3],i,k[4])][r-42] for r in v['rows']] for i in range(j)],
                        dtype=np.int64)
            assert lo.tolist()==d['lower_raw_values']
            zz=(n['unit_pivots'][j]*np.asarray(d['orthogonal_value'],dtype=np.int64)
                - ca[j,:j]@(diag[:j,None]*lo%P))*pow(int(diag[j]),-1,P)%P
            assert zz.tolist()==v['values']
        total.append(m)
    out=dict(schema='p05-materialized-64-audit-v1',seed_64=UNIT64,materialized=N.W.digest(a.materialized),
             target_sha256=TARGET,literal_cells=len(recorded),completed_read_jobs=len(total),
             counted_move_total=sum(total),max_job_moves=max(total,default=0),
             seconds=s['seconds'],rss_bytes=s['rss_bytes'],no_source_or_top_replay=True)
    if not s['panel_passed_by_unit']:
        out.update(materialized_64=False,blocker=s['blocker'])
        a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        return
    v=s['carried_basis']
    assert all(rv[k]==z for k,z in raw.items())
    assert len(recorded)==len(cols)*len(oldrows)
    W=np.asarray(u['literal_functionals'],dtype=np.int64)
    rawnew=np.array([rv[k] for k in cols],dtype=np.int64).T
    H=np.asarray(fd['pivot_columns'],dtype=np.int64)
    assert np.array_equal(W@rawnew%P,H) and J.determinant(H,P)==41334
    E=rawnew[np.asarray(oldrows)-42]
    F=rawnew[[61-42,62-42]]
    ids,ip,Tc,_=N.top_system()
    tops=[ids[j] for j in ip]
    tau=lambda k:Tc[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
    pivot0=list(map(tuple,st['subset_kernel_pivots']))
    assert pivot0+cols==list(map(tuple,v['kernel_pivots']))
    def corrected(k):
        x=np.asarray(raw[k],dtype=np.int64)
        for j in np.flatnonzero(tau(k)):
            x=(x-int(tau(k)[j])*np.asarray(raw[tops[j]],dtype=np.int64))%P
        return x
    O=np.asarray([corrected(k) for k in pivot0],dtype=np.int64).T
    assert np.array_equal(O[np.asarray(oldrows)-42],U) and not (W@O%P).any()
    M=np.column_stack((O,rawnew))
    assert np.array_equal(M,v['corrected_kernel_square'])
    det=J.determinant(M,P)*8949%P
    assert det==v['unit']==55197
    x=np.asarray(fd['correction_weights_mod_prime'],dtype=np.int64)
    z=Q.T.inverse(U)@E%P@x%P
    head=np.asarray(st['subset_kernel_coefficients_mod_prime'],dtype=np.int64)
    assert np.array_equal(np.r_[(head-z)%P,x],v['kernel_coefficients'])
    bo=np.asarray(st['subset_raw_top_coefficients_mod_prime'],dtype=np.int64)
    bp=(bo+sum((int(c)*tau(k) for c,k in zip(z,pivot0,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
    assert bp.tolist()==v['btop']
    assert np.array_equal(M@np.r_[-z,x]%P,np.r_[np.zeros(19,dtype=np.int64),38327,34410,0])
    out.update(materialized_64=True,unit=det,raw_pivot_ids=cols,raw_recovered_61_62=F.tolist(),
               verified_reduction=H.tolist())
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
