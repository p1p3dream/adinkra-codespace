#!/usr/bin/env python3
"""Audit the three natural rows and materialize any new contiguous prefix."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel81_three_rows import A,N,P,Q,J,AUD,SCREEN,AUD81,CAR81,A3


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('--carry-out',type=Path)
    x=p.parse_args()
    D=Q.DOC
    def d(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    a=d('panel80_direct_completion');c=a.with_name(a.stem+'-carry81.json')
    b=d('panel80_missing_recovery');s=d('panel80_candidate_screen')
    assert tuple(map(N.W.digest,(a,c,b,s)))==(AUD81,CAR81,AUD,SCREEN)
    aa,cc,bb,ss,r=map(A.load,(a,c,b,s,x.ledger))
    assert r['parent']==AUD81 and r['carry']==CAR81
    old=cc['carried_basis']
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    piv=list(map(tuple,old['kernel_pivots']))
    raw={tuple(k):v[:] for k,v in old['raw_cache']}
    tau=lambda k:T[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    G=np.array(old['corrected_kernel_square'],dtype=np.int64)
    W=A3@np.column_stack((-np.asarray(bb['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    rho=A3@np.asarray(bb['natural_rows_80_to_83_residual'],dtype=np.int64)%P
    assert (16507,rho.tolist())==(aa['natural_unit81'],aa['residual_rows_81_to_83'])
    assert rho.tolist()==r['residual'] and not (A3@aa['chosen_natural_projection']%P).any()
    assert J.determinant(G,P)*8949%P==16507
    def corr(k):
        v=np.array(raw[k],dtype=np.int64)
        for j in np.flatnonzero(tau(k)):v=(v-int(tau(k)[j])*np.array(raw[tops[j]],dtype=np.int64))%P
        return v
    base=np.array([corr(k) for k in piv],dtype=np.int64).T
    assert np.array_equal(base[:39],G) and not (W@base%P).any()
    for q in r['measured_cells']:
        k=tuple(q['id']);p=q['row']-42
        y=raw.setdefault(k,[None]*42)
        assert y[p] is None
        y[p]=q['value']
        assert q['charged']<=Q.CAP
    factors={}
    controls={}
    for f in r['frames']:
        k=(f['type'],f['highest'],f['mode'])
        factors[k]=f['normalization']
        if k[0]=='scalar':
            for u in f['right']:
                assert u['proof']['literal_native_norm']*u['proof']['norm_inverse']%P==1
                controls[u['copy']]=u['proof']['literal_native_norm']
        else:
            n=f['normalization']['copy_normalization']['unit_pivots']
            assert all(n)
            assert all(n[u['copy']]==u['proof']['full_highest_norm'] for u in f['right'])
    gained=[]
    Gq=[]
    a0=[]
    done=set()
    for a in r['attempts']:
        k=tuple(a['id']);assert k not in done
        done.add(k)
        v0=np.array(raw[k],dtype=np.int64)
        v=corr(k);z=W@v%P
        assert v0.tolist()==a['raw'] and (W@v0%P).tolist()==a['raw_projection']
        assert v.tolist()==a['corrected'] and z.tolist()==a['natural']
        if Q.B.minor(np.column_stack(Gq+[z]))['rank']>len(Gq):
            assert a['independent_gain']
            Gq.append(z)
            gained.append((k,v))
        a0.append(dict(id=k,natural=z.tolist()))
    H=np.column_stack(Gq) if Gq else np.zeros((3,0),dtype=np.int64)
    assert H.tolist()==r['natural_gain_matrix'] and len(gained)==r['gain_rank']
    aug=Q.B.minor(np.column_stack((H,rho)))['rank']
    assert aug==r['augmented_rank']
    o=dict(schema='p05-d9-panel81-three-row-audit-v1',ledger=N.W.digest(x.ledger),parent=AUD81,carry=CAR81,
           prime=P,natural_unit81=16507,reduced_residual=rho.tolist(),prior_gain_maps_to_zero=True,
           direct_two_form_retired_on_reduction=True,cache_only_joins=len(r['completed_cache_joins']),
           newly_top_readable=len(r['new_top_readable_direct']),finished=len(done),actual_projections=a0,
           natural_gain_ids=[k for k,_ in gained],gain_rank=len(gained),augmented_rank=aug,
           scalar_native_norms=controls,measurements=len(r['measured_cells']),
           max_transaction=max((q['charged'] for q in r['measured_cells']),default=0),
           unsettled_ids=r['unfinished'],blockers=r['blockers'],panel_passed_by_unit=r['panel_passed_by_unit'])
    if gained:
        m=Q.B.minor(H)
        I=sorted(m['rows']);J0=m['cols']
        de=J.determinant(H[np.ix_(I,J0)],P)
        assert de
        assert r['natural_subminor']['unit']==16507*de%P
        o['verified_subminor']=r['natural_subminor']
    prefix=0
    for n in range(1,4):
        if Q.B.minor(H[:n])['rank']==n:prefix=n
        else:break
    if prefix:
        m=Q.B.minor(H[:prefix])
        j=m['cols']
        H0=H[:prefix,j]
        zz=Q.T.inverse(H0)@rho[:prefix]%P
        ek=[gained[i][0] for i in j]
        e=np.column_stack([gained[i][1] for i in j])
        M=np.column_stack((base[:39+prefix],e[:39+prefix]))
        dt=np.r_[(-Q.T.inverse(G)@e[:39]@zz)%P,zz]
        assert np.array_equal(M@dt%P,np.r_[np.zeros(39,dtype=np.int64),rho[:prefix]])
        v=piv+ek
        tc=np.array([tau(k) for k in v],dtype=np.int64).T
        dc=tc@dt%P
        b0=np.array(old['btop']); c0=np.r_[old['kernel_coefficients'],np.zeros(prefix,dtype=np.int64)]
        b1=(b0-dc)%P; c1=(c0+dt)%P
        assert np.array_equal((b1+tc@c1)%P,(b0+tc@c0)%P)
        raw_delta=sum((int(z)*np.array(raw[k][39:]) for k,z in zip(v,dt,strict=True) if z),
                      start=np.zeros(3,dtype=np.int64))
        raw_delta-=sum((int(z)*np.array(raw[k][39:]) for k,z in zip(tops,dc,strict=True) if z),
                      start=np.zeros(3,dtype=np.int64))
        remaining=(rho-raw_delta)%P
        assert not remaining[:prefix].any()
        assert np.array_equal(raw_delta%P,H[:,j]@zz%P)
        unit=J.determinant(M,P)*8949%P
        assert unit==16507*J.determinant(H0,P)%P
        o.update(natural_prefix_size=81+prefix,natural_prefix_unit=unit,remaining_residual=remaining[prefix:].tolist())
        if prefix==3:
            assert r['panel_passed_by_unit'] and r['combined_unit']==unit
        if x.carry_out:
            body=dict(schema='p05-d9-materialized-extended-81-v1',parent_proof=N.W.digest(x.ledger),
                    target_sha256=r['target_sha256'],chart_sha256=r['chart_sha256'],
                    stop=81+prefix,panel_passed_by_unit=True,
                    carried_basis=dict(unit=unit,kernel_pivots=v,corrected_kernel_square=M.tolist(),
                           kernel_coefficients=c1.tolist(),btop=b1.tolist(),raw_cache=list(raw.items())))
            x.carry_out.write_text(json.dumps(body,sort_keys=True,indent=2)+'\n')
            o['extended_carry']=N.W.digest(x.carry_out)
    print(json.dumps(o,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
