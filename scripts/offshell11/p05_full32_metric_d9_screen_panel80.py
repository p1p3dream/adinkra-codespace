#!/usr/bin/env python3
"""Screen genuine candidates only, after the independently recovered 80 carry."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_recover_panel80 import A,B,N,P,Q,PANEL,CARRY,ERRORS,Dual,compress,inputs,fold
from p05_full32_metric_d9_disjoint_panels import J,TARGET,left_transpose
from p05_full32_metric_b8_traceless_block import weight_multiplicity
from p05_full32_metric_b8_traceless_shapovalov import read_highs
from p05_full32_metric_d9_schur_continuation import mix

AUD='e6fc91848bc9255e126e286eae82ff1c98b1de1663a8ee60208cf8b46c08c3af'
U=np.array([[1,0,32921,0],[1,13657,27379,0],[0,0,1,12623],[0,1,23918,17513]],dtype=np.int64)
S=('scalar','21111',1)
T='symmetric_traceless'


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    d=Q.DOC
    a=d/'p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203.json'
    l=d/'p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203-ledger.json'
    c=d/'p05_full32_metric_d9_genuine_final80_direct-20261203-carry.json'
    p0=d/'p05_full32_metric_d9_genuine_panel80_joint-20261203-ledger.json'
    assert tuple(map(N.W.digest,(a,c,p0)))==(AUD,CARRY,PANEL)
    a0,c0,b=map(A.load,(a,c,p0))
    assert N.W.digest(l)==a0['recovery']
    r=A.load(l)
    assert not a0['next_elimination_missing_top_cells'] and a0['old_pivot_elimination_verified']
    rho=np.array(a0['natural_rows_80_to_83_residual'],dtype=np.int64)
    assert rho.tolist()==[62027,61189,51207,17120]
    c0=c0['carried_basis']
    piv=list(map(tuple,c0['kernel_pivots']))
    G,K,L=[np.array(z,dtype=np.int64) for z in (c0['corrected_kernel_square'],
                   a0['corrected_old_kernel_offblock'],a0['old_row_elimination'])]
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert np.array_equal(L@G%P,K) and not (W@np.vstack((G,K))%P).any()
    assert J.determinant(G,P)*8949%P==27220 and J.determinant(U,P)
    assert (U@rho%P).tolist()==[57865,43461,3188,44626]
    assert np.count_nonzero(U@W%P,axis=1).tolist()==[27,27,33,34]
    assert (27220*rho%P).tolist()==[29812,20760,26307,21048]
    raw={tuple(k):v[:] for k,v in b['raw_cache']}
    for z in r['new_kernel_cells']:
        k=tuple(z['id']); j=z['row']-42
        assert raw.setdefault(k,[None]*42)[j] is None
        raw[k][j]=z['value']
    for j,row in r['row_results'].items():
        for z in row['top_scalar']:
            k=tuple(z['id']); j0=int(j)-42
            assert raw.setdefault(k,[None]*42)[j0] is None
            raw[k][j0]=z['raw']
    ids,ip,Tc,_=N.top_system()
    idx={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    tau=lambda k:Tc[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def vals(k):
        return raw.get(k,[None]*42)
    ready=lambda k:all(j is not None for j in vals(k))
    topready=lambda k:all(ready(tops[j]) for j in np.flatnonzero(tau(k)))
    def corr(k):
        v=np.asarray(vals(k),dtype=np.int64)
        for j in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[j])*np.asarray(vals(tops[j]),dtype=np.int64))%P
        return v
    assert np.array_equal(np.array([corr(k) for k in piv],dtype=np.int64).T,np.vstack((G,K)))
    iv=A.load(d/'p05_full32_metric_d9_genuine_final80_full31100-20261203-inventory.json')
    unseen={tuple(k) for z in iv['unread_inventory'] if z['mode']=='direct' and z['type']==T
                for k in z['unread_ids']}
    eligible=[k for k in ids if k[0]==T and k not in tops and k not in piv and topready(k)]
    fresh=sorted([k for k in eligible if k in unseen],key=lambda k:({'21111':0,'22000':1,'22111':2}[k[1]],k))
    assert len(fresh)==14 and topready(S) and not ready(S)
    rest=sorted([k for k in eligible if k not in unseen],key=lambda k:(
       sum(x is None for x in vals(k)),{'21111':0,'22100':1,'22000':2,'22111':3,'22200':4}.get(k[1],5),k))
    w,y=inputs()
    lit=[w[i] for i in range(42,84)]
    reader=Dual(lit,W,lambda _:None,check_left=False).reader
    sf,*_=reader.high(*S[:2])
    pp=N.E.packets(sf,lit)
    fp=sum([fold(pp,z,j) for j,z in enumerate(U@W%P)],[])
    costs={}
    for name in ('21111','22000','22111'):
        h=tuple(map(int,name))
        measure=lambda p:sum(weight_multiplicity(h,z[2])*(len(z[3])+len(z[4])) for z in p)
        costs[name]={'natural':measure(pp),'specified_folded':measure(fp)}
        assert costs[name]['natural']<costs[name]['specified_folded']
    assert costs=={'21111':{'natural':9738,'specified_folded':26102},'22000':{'natural':3546,'specified_folded':9546},
                   '22111':{'natural':54914,'specified_folded':144734}}
    out=dict(schema='p05-d9-genuine-panel80-candidate-v1',parent=AUD,target_sha256=TARGET,
             chart_sha256=B.CHART,prime=P,start=80,stop=84,old_unit=27220,panel_passed_by_unit=False,
             residual=rho.tolist(),old_zero_control=True,alternative_basis=U.tolist(),
             alternative_basis_cost=costs,chosen_basis='natural literal plus audited L',
             priority_ids=[S]+fresh,other_ready_direct_ids=rest,preflights=[],reads=[],attempts=[],gain_ids=[],
             no_completed_read_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        f=x.out.with_suffix('.tmp');f.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');f.replace(x.out)
    gain=[]
    tested=set()
    def record(k):
        assert k not in tested and ready(k) and topready(k)
        z=corr(k)
        v=W@z%P
        assert np.array_equal(v,(z[38:]-L@z[:38])%P)
        rho0=Q.B.minor(np.column_stack([a[1] for a in gain]+[v]))['rank']
        new=rho0>len(gain)
        if new:gain.append((k,v,z))
        tested.add(k)
        terms=[(tops[j],int(tau(k)[j]),(W@np.array(vals(tops[j]),dtype=np.int64)%P).tolist()) for j in np.flatnonzero(tau(k))]
        out['attempts'].append(dict(id=k,gain=new,natural=v.tolist(),raw_natural=(W@np.array(vals(k))%P).tolist(),
                                    projected_top_terms=terms,
                                    transformed=(U@v%P).tolist(),raw_values=vals(k),corrected_values=z.tolist()))
        out['gain_ids']=[a[0] for a in gain]
        save()
    def high(typ,lab):
        if (typ,lab)==(T,'22000') and (typ,lab) not in reader.frames:
            f=reader.b.reader.frame(typ)
            ph=reader.b.reader.s2[lab]
            fixed=next(t.parent for t in Path('/tmp').glob('p05*/22000/E-highest.out')
                       if N.W.digest(t)==ph['E']['output_sha256']
                       and t.with_name('R-highest.out').exists()
                       and N.W.digest(t.with_name('R-highest.out'))==ph['R']['output_sha256'])
            e,raw0=read_highs(fixed,tuple(map(int,lab)),f,ph)
            y,n=Q.B.orthogonal_highs(f,raw0)
            assert len(e)==1 and len(y)==2 and [(t['left'],t['right']) for t in
                 ph['normalized_projection_pairings']]==[(0,0),(0,1)]
            reader.frames[typ,lab]=(f,e,y,dict(E=ph['E']['output_sha256'],R=ph['R']['output_sha256'],
                                            copy_normalization=n,archived_orthogonal_convention=True))
        return reader.high(typ,lab)
    def frame_batch(keys):
        typ,lab=keys[0][:2]
        assert all(k[:2]==(typ,lab) for k in keys)
        mode=keys[0][-1] if len(keys[0])==5 else 'direct'
        assert all((k[-1] if len(k)==5 else 'direct')==mode for k in keys)
        todo=[k for k in keys if k not in tested]
        for k in list(todo):
            if ready(k):
                record(k)
                todo.remove(k)
                if len(gain)==4:return
        if not todo:return
        js=sorted({i for k in todo for i in range(42,84) if vals(k)[i-42] is None})
        assert js
        f,lo,hi,n=high(typ,lab)
        pp0=pp if mode=='direct' else sum(
           [Q.packets(f,p,lit) for p in ([True,False] if mode=='full' else [mode=='active'])],[])
        pick={j:i for i,j in enumerate(js)}
        packets=[(pick[k+42],w,h,q,e,g) for k,w,h,q,e,g in pp0 if k+42 in pick]
        H=tuple(map(int,lab))
        g,s=compress(packets,H,emit=True,nrows=len(js),work_cap=Q.CAP)
        prep=sum(g['arithmetic_work'])
        pba=[(0,w,w,dict(q),{},()) for w,q,_ in s]
        pl=Q.FactoredPlan(f,H,{z[2] for z in pba})
        out['preflights'].append(dict(type=typ,highest=lab,mode=mode,rows=js,prep=prep,
           compressed_packets=len(s),basis_sha256=g['compressed_packet_digest'],normalization=n))
        save()
        rrights=defaultdict(list)
        for k in todo:
            i,j=k[2:4] if mode!='direct' or typ!= 'scalar' else divmod(k[2],len(hi))
            rrights[j].append((i,k))
        for j,LKs in rrights.items():
            local=[]
            rr=None
            try:
                if typ=='scalar':
                    rr,k0=Q.scalar_right(f,pl,hi[j],pba,Q.CAP-prep)
                    if lab=='21111':
                        rnorm=pow(k0['norm_inverse'],-1,P)
                        assert rnorm
                elif int(lab[0])==2 or mode!='direct':
                    props=n['copy_normalization']
                    if mode=='direct':
                        h0=hi[j]
                        nu=props['unit_pivots'][j]
                    else:
                        h0=mix(hi,Q.T.inverse(np.asarray(props['change_matrix'],dtype=np.int64))[j])
                        nu=props['original_highest_copy_gram'][j][j]
                    rr,k0=B.S.full_right(f,pl,h0,pba,Q.CAP-prep)
                    assert pow(nu,-1,P)==k0['norm_inverse']
                else:
                    rr,k0=B.factored_read_right(f,pl,hi[j],pba,Q.CAP-prep,weyl_form=B.S.weyl)
                    assert n['copy_normalization']['unit_pivots'][j]==k0['full_highest_norm']
                cost=prep+k0['moves']
                for i0,j0 in enumerate(js):
                    sub=[(a,k) for a,k in LKs if vals(k)[j0-42] is None]
                    if not sub:continue
                    pk=[(0,w,w,{},dict(e[i0]),()) for w,q,e in s]
                    d1={t:{p:y for p,y in v.items() if pk[p][4]} for t,v in rr.items()}
                    yy,ss=left_transpose(f,pl,[lo[t] for t,k in sub],pk,{t:v for t,v in d1.items() if v},Q.CAP-cost)
                    assert cost+ss['moves']<=Q.CAP
                    for (_,k),v in zip(sub,yy,strict=True):
                        z=raw.setdefault(k,[None]*42)
                        assert z[j0-42] is None
                        z[j0-42]=v
                        out['reads'].append(dict(id=k,row=j0,value=v,transaction_moves=cost+ss['moves']))
                        local.append((k,j0))
                out.setdefault('shared_rights',[]).append(dict(highest=lab,mode=mode,right=j,proof=k0,rows=js,
                  count_literal_cells=len(local)))
            except ERRORS as e:
                out.setdefault('blockers',[]).append(dict(ids=[k for _,k in LKs],error=repr(e),completed_cells=len(local)))
            for _,k in LKs:
                if ready(k):
                    record(k)
                if len(gain)==4:break
            save()
            if len(gain)==4:return
    gauges=sorted(k for k,v in raw.items() if len(k)==5 and k not in piv and all(z is not None for z in v[:38]))
    assert len(gauges)==7
    out['cached_prefix_gauge_ids']=gauges
    if x.resume:
        past=A.load(x.resume)
        assert past['parent']==AUD and past['residual']==rho.tolist() and past['bounded_span_only']
        for z in past['reads']:
            k=tuple(z['id'])
            i=z['row']-42
            v=raw.setdefault(k,[None]*42)
            assert v[i] is None
            v[i]=z['value']
        for j in ('preflights','reads','shared_rights'):
            out[j]=past[j]
        out.update(resumed=N.W.digest(x.resume),earlier_metadata_blockers=past['blockers'])
        for old in past['attempts']:
            record(tuple(old['id']))
            assert out['attempts'][-1]==old or json.loads(json.dumps(out['attempts'][-1]))==old
    save()
    # Complete joins require no new physical contraction.
    for k in fresh+rest:
        if k not in tested and ready(k):
            record(k)
            if len(gain)==4:break
    if len(gain)<4 and S not in tested:
        frame_batch([S])
    if len(gain)<4:
        for ks in (fresh,rest):
            groups={}
            for k in ks:
                if k not in tested:groups.setdefault(k[:2],[]).append(k)
            for keys in groups.values():
                try:
                    frame_batch(keys)
                except ERRORS as e:
                    out.setdefault('blockers',[]).append(dict(ids=keys,error=repr(e),stage='shared frame preflight'))
                    save()
                if len(gain)==4:break
            if len(gain)==4:break
    if len(gain)<4:
        groups={}
        for k in gauges:
            if k not in tested:groups.setdefault((*k[:2],k[-1]),[]).append(k)
        for keys in groups.values():
            try:
                frame_batch(keys)
            except ERRORS as e:
                out.setdefault('blockers',[]).append(dict(ids=keys,error=repr(e),stage='cached-prefix gauge preflight'))
                save()
            if len(gain)==4:break
    out['untested_ids']=[k for k in [S]+fresh+rest+gauges if k not in tested]
    H=np.column_stack([a[1] for a in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    out.update(gain_rank_mod_prime=len(gain),
               target_augmented_rank_mod_prime=Q.B.minor(np.column_stack((H,rho)))['rank'])
    if len(gain)==4:
        delta=Q.T.inverse(H)@rho%P
        E=np.column_stack([a[2] for a in gain])
        M=np.column_stack((np.vstack((G,K)),E))
        unit=27220*J.determinant(H,P)%P
        assert J.determinant(M,P)*8949%P==unit and np.array_equal(H@delta%P,rho)
        dk=(-Q.T.inverse(G)@E[:38]@delta)%P
        assert np.array_equal(M@np.r_[dk,delta]%P,np.r_[np.zeros(38,dtype=np.int64),rho])
        kernels=piv+[a[0] for a in gain]
        c_start=np.array(c0['kernel_coefficients'],dtype=np.int64)
        b_start=np.array(c0['btop'],dtype=np.int64)
        c_next=np.r_[(c_start+dk)%P,delta]
        t0=np.array([tau(k) for k in kernels],dtype=np.int64).T@np.r_[dk,delta]%P
        b_next=(b_start-t0)%P
        transfer=sum((int(x)*np.array(vals(k)[38:],dtype=np.int64) for x,k in zip(np.r_[dk,delta],kernels,strict=True) if x),
                     start=np.zeros(4,dtype=np.int64))
        transfer-=sum((int(x)*np.array(vals(k)[38:],dtype=np.int64) for x,k in zip(t0,tops,strict=True) if x),
                      start=np.zeros(4,dtype=np.int64))
        old_witness=np.array([r['row_results'][str(j)]['old_witness'] for j in range(80,84)],dtype=np.int64)
        assert np.array_equal((old_witness+transfer)%P,y[80:84])
        out.update(panel_passed_by_unit=True,combined_unit=unit,panel_unit=J.determinant(H,P),
                   projected_pivot_square=H.tolist(),panel_coefficients_mod_prime=delta.tolist(),
                   all_new_rows_substituted=True,actual_new_targets=y[80:84].tolist(),natural_rows=list(range(84)),
                   carried_basis=dict(btop=b_next.tolist(),kernel_coefficients=c_next.tolist(),unit=unit,
                                      corrected_kernel_square=M.tolist(),kernel_pivots=kernels,
                                      raw_cache=[(k,v) for k,v in raw.items()]))
    else:
        out['bounded_span_only']=True
    save()


if __name__=='__main__':
    main()
