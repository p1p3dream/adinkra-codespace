#!/usr/bin/env python3
"""Distinct full-quadric and radical candidates on the verified Schur rows."""
from argparse import ArgumentParser
from collections import defaultdict
from math import prod
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    A,B,N,P,Q,J,B8,Dual,inputs,ERRORS,fold,compress,projection_form,weyl)
from p05_full32_metric_d9_panel83_grouped_cache import sha,d9,S,T
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_schur_continuation import mix

AP='9f13c210af2910e56247e10fab8d256998a55e082b510382bd2a8db6b5e94ca6'


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    au=d9('panel84_87_resume_audit')
    assert sha(au)==AP
    a=A.load(au)
    ef=d9('panel84_87_grouped_resume')
    v=A.load(ef)
    p=A.load(x.carry)
    assert v['carry']==a['carry']==sha(x.carry) and p['natural_unit84']==52470
    assert v['old_all_84_columns_on_new_rows_verified'] and p['wave_substitution_exact_mod_prime']
    words,y=inputs()
    assert p['verified_product']==y[:84].tolist()
    tops=list(map(tuple,p['top_ids']));piv=list(map(tuple,p['kernel_ids']))
    k0=np.array(p['corrected_kernel'],dtype=np.int64)
    L=np.array(v['prefix_eliminator'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((k0,v['old_kernel_cross']))%P).any()
    assert J.determinant(k0,P)*8949%P==52470
    rho=np.array(v['projected_target'],dtype=np.int64)
    assert rho.tolist()==a['projected_target']==[38958,26910,20416,17995]
    rows=list(range(84,88))
    wr=list(range(42,88))
    wl=[words[j] for j in rows]
    raw={tuple(k):{i:z for i,z in enumerate(q,42) if z is not None} for k,q in p['raw_cache']}
    done={tuple(k) for k,q in v['rows84_87_cache']}
    assert done==set(tops+piv)
    for k,q in v['rows84_87_cache']:raw.setdefault(tuple(k),{}).update(zip(rows,q,strict=True))
    tested={tuple(k) for k in a['tested_columns']}
    out=dict(schema='p05-d9-panel84-87-distinct-gauge-v1',parent=AP,carry=sha(x.carry),cross=sha(ef),
         rows=rows,prime=P,cap=Q.CAP,old_unit=52470,target=rho.tolist(),
         selected_cross_unchanged=True,groups=[],literal_groups=[],projected_reads=[],gains=[],
         no_old_top_source_or_projected_direct_replay=True,max_literal_groups=3)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=x.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');q.replace(x.out)
    save()
    f,*_=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader.high(S,'21111')
    rr=[words[k] for k in wr]
    bank={m:Q.packets(f,sgn,rr) for m,sgn in (('radical',False),('active',True))}
    bank['full']=bank['active']+bank['radical']
    opts=defaultdict(list)
    for k,vals in raw.items():
        if (k in done or k in tested or len(k)!=5 or k[0] not in (S,T) or k[1]=='22000'
            or k[4] not in ('active','radical','full') or not all(j in vals for j in range(42,84))):
            continue
        miss=tuple(j for j in rows if j not in vals)
        opts[(k[0],k[1],k[2],k[4],miss)].append(k)
    def subset(pp, rr):
        lookup={i-42:j for j,i in enumerate(rr)}
        return [(lookup[i],a,b,c,d,e) for i,a,b,c,d,e in pp if i in lookup]
    def cost(h,pp):
        return sum(B8.weight_multiplicity(h,w)*(len(q)+len(e)) for _,_,w,q,e,_ in pp)
    priced=[]
    for (typ,h,i,m,mis),ids in opts.items():
        H=tuple(map(int,h))
        q=fold(bank[m],W[0],0)
        # Coefficient-rank compression makes the support gate refer to the
        # actual input after Schur folding, rather than to row 84 by itself.
        a=compress(q,H,nrows=1,work_cap=Q.CAP)
        mc=tuple(j for j in mis if any(W[:,j-42]))
        plan=dict(frame=[typ,h,i,m],ids=ids,missing=list(mc),
               row84_projected_packet_rank=a['shared_packets_after'],
               row84_projected_compression=a['compressed_packet_digest'],
               row84_weighted_exterior=a['multiplicity_weighted_entries_after'][0],
               fresh_packet_proxy=cost(H,subset(bank[m],mc)))
        out['groups'].append(plan)
        if mc and plan['row84_projected_packet_rank']:
            priced.append(((plan['fresh_packet_proxy']/len(ids),plan['fresh_packet_proxy'],h,i),plan))
    priced.sort(key=lambda x:x[0])
    selected=[]
    for kinds in ({'radical'},{'full'},{'active','radical','full'}):
        z=next((q for _,q in priced if q['frame'][3] in kinds and q not in selected),None)
        if z:selected.append(z)
    out['selected_groups']=[q['frame'] for q in selected]
    save()
    gain=[]
    rd=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader
    def calc(k, vv):
        ar=np.array(vv,dtype=np.int64)
        qq=dict(id=k,raw_new=vv[-4:],projected=(W@ar%P).tolist())
        out['projected_reads'].append(qq)
        d=np.array(qq['projected'],dtype=np.int64)
        A0=np.array([r[1] for r in gain]+[d],dtype=np.int64).T
        rank=Q.B.minor(A0)['rank']
        if rank>len(gain):
            gain.append((k,d,ar))
            aug=Q.B.minor(np.column_stack((A0,rho)))['rank']
            out['gains'].append(dict(id=k,projected=d.tolist(),rank=rank,augmented_rank=aug,
                                     modular_target_in_span=aug==rank))
        save()
    for sel in selected:
        if len(gain)==4:break
        typ,h,i,m=sel['frame']
        ids=sel['ids'];mi=sel['missing'];H=tuple(map(int,h))
        q=dict(ids=ids,frame=sel['frame'],fresh_rows=mi,reads=[])
        out['literal_groups'].append(q)
        stage='shared compression'
        try:
            f,lo,hi,n=rd.high(typ,h)
            stat,terms=compress(subset(bank[m],mi),H,emit=True,nrows=len(mi),work_cap=Q.CAP)
            cost0=sum(stat['arithmetic_work'])
            z=[(0,w,w,dict(q0),{},()) for w,q0,_ in terms]
            pl=Q.FactoredPlan(f,H,{x[2] for x in z})
            q.update(archive=n,packet_hash=stat['compressed_packet_digest'],shared_prep=cost0)
            total=cost0
            for key in ids:
                j=key[3]
                stage=('native right',key)
                r=hi[j]
                if typ==S:
                    sf,r0=Q.scalar_right(f,pl,r,z,Q.CAP-total)
                    nm=0
                    for k,c in r.items():
                        a0=[f.geo['weyl_spin'][i] for i in k]
                        k0=(*sorted(u for u,v in a0[:3]),a0[3][0])
                        kk,w=f.F.Rdual(k0)
                        nm+=c*prod(v for _,v in a0)*w*r.get(kk,0)
                    nm%=P
                else:
                    c0=n['copy_normalization']
                    assert c0
                    r=mix(hi,Q.T.inverse(np.array(c0['change_matrix']))[j])
                    nm=projection_form(f,r,weyl(f,r))
                    assert nm==c0['original_highest_copy_gram'][j][j]
                    B.S.weyl=weyl
                    sf,r0=B.S.full_right(f,pl,r,z,Q.CAP-total)
                assert nm*r0['norm_inverse']%P==1
                total+=r0['moves']
                l=dict(id=key,native_norm=nm,right=r0,new_cells=[])
                q['reads'].append(l)
                stage=('missing literal left rows',key)
                save()
                vv=raw[tuple(key)].copy()
                for k,j0 in enumerate(mi):
                    if j0 in vv:continue
                    pk=[(0,w,w,{},dict(e[k]),()) for w,q0,e in terms]
                    r1={j:{k:a for k,a in c.items() if pk[k][4]} for j,c in sf.items()}
                    r1={j:q0 for j,q0 in r1.items() if q0}
                    z0,p0=left_transpose(f,pl,[lo[i]],pk,r1,Q.CAP-total)
                    total+=p0['moves']
                    assert total<=Q.CAP
                    vv[j0]=z0[0]
                    l['new_cells'].append([j0,z0[0]])
                    if z0[0] and 'literal_control' not in q:
                        zz,s0=B.C.compact_columns(f,pl,lo[i],pk,[r1],1,Q.CAP-total)
                        total+=s0['moves']+s0['dot_terms']
                        assert zz==[z0] and total<=Q.CAP
                        q['literal_control']=dict(id=key,row=j0,value=z0[0],forward=s0,backward=p0)
                    save()
                calc(key,[vv[r] for r in wr])
            q['charged']=total
        except ERRORS as exc:
            q['blocker']=dict(stage=stage,detail=repr(exc))
        save()
    A0=np.array([x[1] for x in gain],dtype=np.int64).reshape(-1,4).T
    r0=Q.B.minor(A0)
    ra=Q.B.minor(np.column_stack((A0,rho)))
    out.update(projected_rank=r0['rank'],augmented_rank=ra['rank'],
               pivot_rows=[84+i for i in r0['rows']],pivot_ids=[gain[i][0] for i in r0['cols']])
    if r0['rank']<ra['rank']:
        I=r0['rows']
        J0=r0['cols']
        li=None
        for i in range(4):
            if i in I:continue
            v0=np.eye(4,dtype=np.int64)[i,:]
            if I:v0[I]=(-A0[i,J0]@Q.T.inverse(A0[np.ix_(I,J0)]))%P
            if v0@rho%P:
                assert not (v0@A0%P).any()
                li=v0
                break
        assert li is not None
        out['remaining_separator']=dict(row_order=rows,coefficients=li.tolist(),target=int(li@rho%P))
    if r0['rank']==4:
        U=np.array(p['top_matrix'],dtype=np.int64)
        tau=np.array(p['tau'],dtype=np.int64)
        R=np.array([[raw[k][j] for j in wr] for k in tops],dtype=np.int64).T
        b=np.array([[raw[k][j] for j in wr] for k in piv],dtype=np.int64).T
        E=np.column_stack((b,*[g[2] for g in gain]))%P
        T1=np.column_stack((tau,np.zeros((42,4),dtype=np.int64)))
        K=(E-R@T1)%P
        uu=J.determinant(K,P)*8949%P
        assert uu==52470*J.determinant(A0,P)%P
        bg=Q.T.inverse(U)@y[:42]%P
        z=Q.T.inverse(K)@(y[42:88]-R@bg)%P
        bt=(bg-T1@z)%P
        M=np.block([[U,U@T1%P],[R,E]])
        prod0=M@np.r_[bt,z]%P
        assert np.array_equal(prod0,y[:88]) and J.determinant(M,P)==uu
        out.update(natural_unit88=uu,verified_common_substitution=prod0.tolist(),
                   coefficients=np.r_[bt,z].tolist(),selected_ids=tops+piv+[g[0] for g in gain],
                   literal_raw_matrix=M.tolist())
    save()


if __name__=='__main__':
    main()
