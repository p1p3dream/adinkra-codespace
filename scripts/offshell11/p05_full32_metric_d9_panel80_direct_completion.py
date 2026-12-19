#!/usr/bin/env python3
"""Complete the direct two-form cosets using the rank-increasing top-ID schedule."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_panel80_singleton_top import (
    A,B,N,P,Q,J,AUD,PANEL,CARRY,MATCH,PRE,SCREEN,CLOSE,TARGET,ERRORS,Dual,U,Span,compress,inputs,left_transpose,
    projection_form,PRIMARY,SECONDARY)

SINGLE='78d19a6022d0e85cc250f1530fead0cebe8ce536a95757dc00cceaaf7e5706b7'
ORDER=[11,16,17,18,19,21,22,23,24,25,26,28,35,41,46,2,5,9,6,10,13,14,15,20,27,37,44]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    D=Q.DOC
    def doc(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    plist=[doc(s) for s in ('panel80_singleton_top','panel80_finish_complement','panel80_complete_matched',
                            'panel80_matched','panel80_missing_recovery','panel80_candidate_screen')]
    plist +=[lg(doc('panel80_joint')),doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')]
    assert tuple(map(N.W.digest,plist))==(SINGLE,CLOSE,PRE,MATCH,AUD,SCREEN,PANEL,CARRY)
    sin,kfin,sc,mx,rr,cs,old,car=map(A.load,plist)
    assert sin['known_zero_coefficient_dimension']==29 and kfin['full_direct_reduction_kills_kernel_at_good_prime']
    assert [N.W.digest(lg(t)) for t in plist[:6]]==[z['ledger'] for z in (sin,kfin,sc,mx)]+[rr['recovery'],cs['ledger']]
    si,kf,sp,mp,re,cs0=map(A.load,map(lg,plist[:6]))
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[i] for i in ip]
    keys=list(map(tuple,mp['archived_ids']))
    ki={k:i for i,k in enumerate(keys)}
    U0=np.array(mp['unread_top_matrix'],dtype=np.int64)
    coeffs=T[:,[ix[k] for k in keys]]
    bad=[tops.index(tuple(k)) for k in mp['missing_top_ids']]
    assert np.array_equal(coeffs[bad],U0) and Q.B.minor(U0)['rank']==33
    q0=[ki[k] for k,t,n in PRIMARY+SECONDARY]
    seeds=U0[:,q0]
    assert Q.B.minor(seeds)['rank']==6
    complete=np.column_stack((seeds,U0[:,ORDER]))
    assert len(ORDER)==27 and len(set(ORDER+q0))==33
    assert Q.B.minor(complete)['rank']==33
    raw={tuple(k):v[:] for k,v in old['raw_cache']}
    def vals(k):return raw.get(k,[None]*42)
    def ready(k):return all(v is not None for v in vals(k))
    def put(k,i,v,strict=False):
        z=raw.setdefault(k,[None]*42)
        if z[i-42] is not None:
            assert not strict and z[i-42]==v
        else:z[i-42]=int(v)
    for r in re['new_kernel_cells']+cs0['reads']+si['new_top_cells']:
        put(tuple(r['id']),r['row'],r['value'],True)
    for i,z in re['row_results'].items():
        for r in z['top_scalar']:put(tuple(r['id']),int(i),r['raw'],True)
    for z in si['two_form_recoveries']:
        for i,t in enumerate(z['raw']):put(tuple(z['id']),42+i,t)
    initial={j for j,k in enumerate(tops) if ready(k)}
    assert len(initial)==13
    plan=initial.copy()
    schedule=[]
    for n,i in enumerate(ORDER):
        s=[j for j in np.flatnonzero(coeffs[:,i]) if j not in plan]
        assert len(s)==(2 if n==26 else 1)
        assert Q.B.minor(complete[:,:7+n])['rank']==7+n
        schedule.append(dict(index=i,id=keys[i],new_top_ids=[tops[j] for j in s],
                             new_top_coefficients=[int(coeffs[j,i]) for j in s],new_u_rank=7+n))
        plan.update(s)
    assert len(plan-initial)==28
    G=np.array(car['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(rr['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(rr['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert J.determinant(G,P)*8949%P==27220 and not (W@np.vstack((G,K))%P).any()
    rho=np.array(rr['natural_rows_80_to_83_residual'],dtype=np.int64)
    words,y=inputs()
    wl=[words[i] for i in range(42,84)]
    rd=Dual(wl,W,lambda _:None,check_left=False).reader
    ff,*_=rd.high('two_form','31100')
    pp0=N.E.packets(ff,wl)
    out=dict(schema='p05-d9-panel80-direct-completion-v1',parent=SINGLE,old_unit=27220,prime=P,carry=CARRY,
             target_sha256=TARGET,chart_sha256=B.CHART,start=80,stop=84,cap=Q.CAP,residual=rho.tolist(),
             old_42_top_unit=8949,original_top_system_frozen=True, prior_29_zero_directions_preserved=True,
             schedule=schedule,unavailable_rank_certificate=Q.B.minor(complete),
             raw_syntheses=[],inferred_from_weighted_groups=[],literal_cells=[],frames=[],attempts=[],
             blockers=[],panel_passed_by_unit=False)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        p=x.out.with_suffix('.tmp');p.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');p.replace(x.out)
    save()
    # Import known full natural-chart raw frame responses. Their coefficient
    # matrices are checked literally before any target is synthesized.
    by=defaultdict(list)
    for pr in (mp,sp):
        for j,t in enumerate(pr['trials']):
            for f0,v in enumerate(t['factors']):
                by[v['highest']].append(((pr['schema'],j,f0),np.outer(v['A'],v['B']),v['values']))
    for f0 in kf['frames']:
        for j,v in enumerate(f0['measured']):
            h,i,b=v['key']
            m=len(f0['matrix_basis'])//len(b)
            by[h].append(((kf['schema'],h,j),np.outer(np.eye(m,dtype=np.int64)[i],b),v['values']))
    shapes=sorted({keys[i][1] for i in ORDER})
    for h in shapes:
        if not by[h]:continue
        dim=by[h][0][1].shape
        S=Span(int(np.prod(dim)));rs={}
        for key,m0,v in by[h]:
            x0=m0.reshape(-1)%P
            zz=np.array(v,dtype=np.int64)
            q=S.coefficients(x0)
            if q is None:S.add(key,x0);rs[key]=zz
            else:
                assert np.array_equal(sum((int(c)*rs[k] for k,c in zip(S.key,q,strict=True) if c),
                                          start=np.zeros(42,dtype=np.int64))%P,zz)
        for i in ORDER:
            k=keys[i]
            if k[1]!=h or ready(k):continue
            a=np.zeros(dim,dtype=np.int64);a[k[2:]]=1
            q=S.coefficients(a.reshape(-1))
            if q is None:continue
            v=sum((int(c)*rs[k0] for k0,c in zip(S.key,q,strict=True) if c),start=np.zeros(42,dtype=np.int64))%P
            for j,c in enumerate(v,42):put(k,j,c)
            out['raw_syntheses'].append(dict(id=k,basis=S.key,basis_matrices=S.M.tolist(),coefficients=q.tolist(),raw=v.tolist()))
    save()

    # Each archived top factor gives a literal equation on its own natural
    # row. Only use a unit singleton equation after subtracting known cells.
    eq=defaultdict(list)
    required={tops[j] for j in plan-initial}
    for i,r in re['row_results'].items():
        for g in r['top_groups']:
            h=g['type'],g['highest']
            for t in g['factors']:
                v=[((*h,l,j),int(a)*int(b)%P) for l,a in enumerate(t['A']) for j,b in enumerate(t['B']) if a*b%P]
                eq[int(i)].append((h,t['factor'],v,t['value'][0]))
    def infer():
        change=True
        while change:
            change=False
            for i,groups in eq.items():
                for h,f,es,r in groups:
                    miss=[(k,c) for k,c in es if vals(k)[i-42] is None]
                    if not miss:
                        assert sum(c*vals(k)[i-42] for k,c in es)%P==r
                    elif len(miss)==1 and miss[0][0] in required:
                        k,c=miss[0]
                        yes=[(u,b,vals(u)[i-42]) for u,b in es if u!=k]
                        v=(r-sum(b*t for _,b,t in yes))*pow(c,-1,P)%P
                        put(k,i,v,True)
                        out['inferred_from_weighted_groups'].append(dict(id=k,row=i,value=v,
                            group=h,factor=f,coefficient=c,known_terms=yes,known_rhs=r))
                        change=True
        save()
    infer()
    gain=[]
    tested=set()
    def commit():
        for sn in schedule:
            k=sn['id']
            j=sn['index']
            if j in tested or not ready(k):continue
            c=coeffs[:,j]
            if not all(ready(tops[t]) for t in np.flatnonzero(c)):continue
            v=np.array(vals(k),dtype=np.int64)
            y0=v.copy()
            for t in np.flatnonzero(c):y0=(y0-int(c[t])*np.array(vals(tops[t]),dtype=np.int64))%P
            z=W@y0%P
            res=dict(id=k,index=j,raw_projection=(W@v%P).tolist(),natural=z.tolist(),transformed=(U@z%P).tolist(),
                     raw=v.tolist(),corrected=y0.tolist(),top_terms=[(tops[t],int(c[t])) for t in np.flatnonzero(c)])
            if Q.B.minor(np.column_stack([g[0] for g in gain]+[z]))['rank']>len(gain):
                gain.append((z,y0,k));res['independent_gain']=True
            tested.add(j);out['attempts'].append(res)
            if len(gain)==4:break
        save()
    # Share actual fixed right vectors across all requested left copies and
    # all missing literal rows in a frame. Reuse exact known cells.
    def readframe(typ,h,ks):
        todo=[k for k in dict.fromkeys(ks) if not ready(k)]
        if not todo:return
        f,lo,hi,n=rd.high(typ,h)
        prop=n['copy_normalization']
        nu=prop['unit_norms'] if typ=='two_form' else prop['unit_pivots']
        assert [projection_form(f,v,B.S.weyl(f,v)) for v in hi]==nu and all(nu)
        js=sorted({i for k in todo for i in range(42,84) if vals(k)[i-42] is None})
        tab={v:i for i,v in enumerate(js)}
        pack=[(tab[j+42],w,a,q,e,g) for j,w,a,q,e,g in pp0 if j+42 in tab]
        z,s=compress(pack,tuple(map(int,h)),emit=True,nrows=len(js),work_cap=Q.CAP)
        prep=sum(z['arithmetic_work'])
        pk=[(0,w,w,dict(q),{},()) for w,q,e in s]
        pl=Q.FactoredPlan(f,tuple(map(int,h)),{p[2] for p in pk})
        m=dict(type=typ,highest=h,normalization=n,norm_units=nu,rows=js,keys=todo,
               prep=prep,packet_sha256=z['compressed_packet_digest'],right=[],left=[])
        out['frames'].append(m);save()
        grouped=defaultdict(list)
        for k in todo:grouped[k[3]].append(k)
        for j,keys0 in grouped.items():
            try:
                R,rr0=B.factored_read_right(f,pl,hi[j],pk,Q.CAP-prep,weyl_form=B.S.weyl)
                assert rr0['full_highest_norm']==nu[j]
                charge=prep+rr0['moves']
                m['right'].append(dict(right=j,proof=rr0,base_moves=charge));save()
                for pos,i in enumerate(js):
                    ks0=[k for k in keys0 if vals(k)[i-42] is None]
                    if not ks0:continue
                    pp=[(0,w,w,{},dict(e[pos]),()) for w,q,e in s]
                    z0={k:{p:v for p,v in a.items() if pp[p][4]} for k,a in R.items()}
                    yy,ll=left_transpose(f,pl,[lo[k[2]] for k in ks0],pp,{k:v for k,v in z0.items() if v},Q.CAP-charge)
                    assert charge+ll['moves']<=Q.CAP
                    for k,c in zip(ks0,yy,strict=True):
                        put(k,i,c,True)
                        out['literal_cells'].append(dict(id=k,row=i,value=c,charged=charge+ll['moves']))
                    m['left'].append(dict(right=j,row=i,keys=ks0,proof=ll,charged=charge+ll['moves']))
                    save()
                infer()
                commit()
                if len(gain)==4:return
            except ERRORS as e:
                out['blockers'].append(dict(type=typ,highest=h,right=j,detail=repr(e),
                  missing=[(k,i) for k in keys0 for i in js if vals(k)[i-42] is None]))
                save()

    # Frame-sharing order follows first use in the rank-increasing schedule.
    need={}
    for sn in schedule:
        for k in [sn['id']]+sn['new_top_ids']:
            if not ready(k):need.setdefault(k[:2],[]).append(k)
    for (typ,h),group in need.items():
        if len(gain)==4:break
        try:readframe(typ,h,group)
        except ERRORS as e:
            out['blockers'].append(dict(type=typ,highest=h,detail=repr(e),missing=[
                (k,i) for k in group for i in range(42,84) if vals(k)[i-42] is None]))
            save()
    if len(gain)<4:
        infer();commit()
    h0=np.column_stack([z[0] for z in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    rank=Q.B.minor(h0)
    out.update(gain_rank=len(gain),gains=[z[2] for z in gain],natural_gain_matrix=h0.tolist(),
               augmented_rank=Q.B.minor(np.column_stack((h0,rho)))['rank'],
               tested_indices=sorted(tested),unfinished_indices=[s['index'] for s in schedule if s['index'] not in tested],
               outstanding_top_cells=[(k,i) for k in sorted(required) for i in range(42,84) if vals(k)[i-42] is None])
    if gain:
        I=sorted(rank['rows'])
        dc=J.determinant(h0[np.ix_(I,rank['cols'])],P)
        assert dc
        out['natural_subminor']=dict(rows=[80+i for i in I],unit=27220*dc%P,det=dc,
                                    ids=[gain[i][2] for i in rank['cols']])
    if len(gain)==4:
        E0=np.column_stack([r[1] for r in gain])
        H0=np.column_stack((np.vstack((G,K)),E0))
        co=Q.T.inverse(h0)@rho%P
        delta=np.r_[(-Q.T.inverse(G)@E0[:38]@co)%P,co]
        assert np.array_equal(H0@delta%P,np.r_[np.zeros(38,dtype=np.int64),rho])
        kp=list(map(tuple,car['carried_basis']['kernel_pivots']))+[z[2] for z in gain]
        tau=lambda k:T[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
        dt=np.array([tau(k) for k in kp],dtype=np.int64).T@delta%P
        c1=(np.r_[car['carried_basis']['kernel_coefficients'],np.zeros(4,dtype=np.int64)]+delta)%P
        b1=(np.array(car['carried_basis']['btop'])-dt)%P
        ch=sum((int(c)*np.array(vals(k)[38:]) for k,c in zip(kp,delta,strict=True) if c),start=np.zeros(4,dtype=np.int64))
        ch-=sum((int(c)*np.array(vals(k)[38:]) for k,c in zip(tops,dt,strict=True) if c),start=np.zeros(4,dtype=np.int64))
        assert np.array_equal((np.array([re['row_results'][str(j)]['old_witness'] for j in range(80,84)])+ch)%P,y[80:84])
        unit=out['natural_subminor']['unit']
        assert J.determinant(H0,P)*8949%P==unit
        out.update(panel_passed_by_unit=True,combined_unit=unit,all_new_rows_substituted=True,
                   carried_basis=dict(unit=unit,btop=b1.tolist(),kernel_coefficients=c1.tolist(),kernel_pivots=kp,
                                      corrected_kernel_square=H0.tolist(),raw_cache=list(raw.items())))
    if len(tested)==27 and not gain:
        out['all_56_archived_direct_two_form_vanish_mod_prime']=True
        out['distinct_scalar_preflight']=[]
        save()
        try:
            f,lo,hi,n=rd.high('scalar','21111')
            assert len(lo)==1 and len(hi)==2
            for mode in ('active','radical'):
                pp=Q.packets(f,mode=='active',wl)
                r,s=compress(pp,(2,1,1,1,1),emit=True,nrows=42,work_cap=Q.CAP)
                qid=[('scalar','21111',0,j,mode) for j in range(2)]
                assert all(not ready(k) for k in qid)
                out['distinct_scalar_preflight'].append(dict(ids=qid,mode=mode,normalization=n,
                    preparations=sum(r['arithmetic_work']),weighted_exterior=r['multiplicity_weighted_entries_after'],
                    compressed_packets=r['shared_packets_after'],packet_sha256=r['compressed_packet_digest'],
                    no_physical_read=True))
        except ERRORS as e:
            out['distinct_scalar_preflight_blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
