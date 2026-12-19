#!/usr/bin/env python3
"""Check literal row order, controls, and nested Schur carries through row 67."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_materialize_68 import A,J,N,P,Q,M64,SEAL,FOLDED,LITERAL,TARGET,Y


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('materialized64','audit66','fold66','literal66','fold68','audit68','materialized68','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    assert all(N.W.digest(f)==s for f,s in ((a.materialized64,M64),(a.audit66,SEAL),
                                            (a.fold66,FOLDED),(a.literal66,LITERAL)))
    m,o,f,l,h,au,s=map(A.load,(a.materialized64,a.audit66,a.fold66,a.literal66,a.fold68,a.audit68,a.materialized68))
    assert s['parent']==SEAL and s['parent_fold68']==au['folded_ledger']==N.W.digest(a.fold68)
    assert s['old_materialized64']==M64 and s['target_sha256']==TARGET
    raw0={tuple(k):vals for k,vals in l['raw_cache']}
    raw={tuple(k):vals for k,vals in s['raw_snapshot']}
    for k,v in raw0.items():
        assert all(x is None or raw[k][i]==x for i,x in enumerate(v))
    seen=set()
    ct=0
    costs=[]
    rights=set()
    for t in s['reads']:
        k=tuple(t['id'])
        for j,v in zip(t['rows'],t['values'],strict=True):
            assert j>=42 and (k,j) not in seen
            assert raw.get(k)[j-42]==v and raw0.get(k,[None]*26)[j-42] is None
            seen.add((k,j))
        p0=t['proof']
        if p0.get('route')=='literal prefix dual with shared right':
            j=t['rows'][0]
            grp=(k,tuple(p0['group']))
            r=p0['shared_right']['moves']
            l0=p0['transpose']['moves']
            assert r+l0<=Q.CAP and p0['transpose']['peak']<=2_000_000
            costs.append(l0+(r if grp not in rights else 0))
            rights.add(grp)
            n=p0['highest_normalization']['copy_normalization']
            i=k[3]
            d=np.diag(np.asarray(n['original_highest_copy_gram'],dtype=np.int64))
            assert d[i]==p0['raw_norm']
            v0=np.asarray(p0['orthogonal_or_raw_values'],dtype=np.int64)
            if p0['orthogonal']:
                low=np.asarray(p0['prior_raw'],dtype=np.int64)
                a0=np.array([[raw[*k[:2],ll,c,k[4]][j-42] for c in range(i)] for ll in p0['transformed_left']],
                            dtype=np.int64)
                assert np.array_equal(low,a0)
                T0=np.asarray(n['change_matrix'],dtype=np.int64)
                assert p0['shared_right']['norm_inverse']==pow(n['unit_pivots'][i],-1,P)
                v0=(n['unit_pivots'][i]*v0-(low@(T0[i,:i]*d[:i]%P))%P)*pow(int(d[i]),-1,P)%P
            else:
                assert p0['shared_right']['norm_inverse']==pow(int(d[i]),-1,P)
            assert [int(v0[0])]==t['values']
            for jj,left in enumerate(p0['transformed_left'][1:],1):
                assert v0[jj]==raw[*k[:2],left,k[3],k[4]][j-42]
                ct+=1
        else:
            assert p0['total_block_moves']<=Q.CAP
            costs.append(p0['total_block_moves'])
    out=dict(schema='p05-materialized-68-audit-v1',materialized=N.W.digest(a.materialized68),
             folded_68_audit=N.W.digest(a.audit68),target_sha256=TARGET,
             literal_cells=len(seen),dual_cached_control_cells=ct,
             measured_moves=sum(costs),seconds=s['seconds'],rss_bytes=s['rss_bytes'])
    if not s['panel_passed_by_unit']:
        out.update(materialized_68=False,blocker=s['blocker'])
        a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        return
    k0=list(map(tuple,m['carried_basis']['kernel_pivots']))
    k1=[tuple(v['id']) for v in o['candidates']]
    k2=list(map(tuple,h['pivot_ids']))
    assert k0+k1+k2==list(map(tuple,s['carried_basis']['kernel_pivots']))
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    tau=lambda k:Tc[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def col(k):
        v=np.asarray(raw[k],dtype=np.int64)
        for i in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[i])*np.asarray(raw[top[i]],dtype=np.int64))%P
        return v
    G=np.asarray([col(k) for k in k0+k1+k2],dtype=np.int64).T
    assert G.tolist()==s['carried_basis']['corrected_kernel_square']
    ix=[*range(22),65-42,67-42]
    assert J.determinant(G[:22,:22],P)*8949%P==55197
    assert J.determinant(G[ix,:24],P)*8949%P==48503
    W=np.asarray(h['literal_functionals'],dtype=np.int64)
    assert not (W@G[:,:24]%P).any()
    H=W@G[:,24:]%P
    assert H.tolist()==h['pivot_columns']
    assert J.determinant(H,P)*48503%P==30334
    unit=J.determinant(G,P)*8949%P
    assert unit==35187==s['unit']==s['carried_basis']['unit']
    c0=np.asarray(m['carried_basis']['kernel_coefficients'],dtype=np.int64)
    b0=np.asarray(m['carried_basis']['btop'],dtype=np.int64)
    x=np.asarray(o['correction_weights_mod_prime'],dtype=np.int64)
    z=np.asarray(h['correction_coefficients_mod_prime'],dtype=np.int64)
    F=np.array([64-42,65-42,66-42,67-42],dtype=np.int64)
    c2=np.asarray(s['carried_basis']['kernel_coefficients'],dtype=np.int64)
    b2=np.asarray(s['carried_basis']['btop'],dtype=np.int64)
    assert c2[24:].tolist()==z.tolist()
    delta=c2-np.r_[c0,np.zeros(4,dtype=np.int64)]
    assert not (G[:22]@delta%P).any()
    assert (G[F]@delta%P).tolist()==l['residual_after_old_witness']
    assert np.array_equal((b2-b0+sum((int(v)*tau(k) for v,k in zip(delta,k0+k1+k2,strict=True)),
                                     start=np.zeros(42,dtype=np.int64)))%P,np.zeros(42,dtype=np.int64))
    out.update(materialized_68=True,unit=unit,appended_order_unit=30334,contiguous_prefix=68)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
