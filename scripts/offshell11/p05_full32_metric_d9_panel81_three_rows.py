#!/usr/bin/env python3
"""Use the literal 81 carry for newly available direct and costed full-quadric reads."""
from argparse import ArgumentParser
from collections import defaultdict
from math import prod
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel80_direct_completion import (
    A,B,N,P,Q,J,AUD,SCREEN,TARGET,ERRORS,Dual,compress,inputs,left_transpose,projection_form)
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_b8_traceless_block import weight_multiplicity

AUD81='d8b2b52473984a762fdaeb2ccca564640779d71c5308095af8560d636ce3295d'
CAR81='4baa836f4f8e524dd61b3c52ae74debb6d6529da66de3700b635c84ee085d669'
ST='symmetric_traceless'; TF='two_form'
A3=np.array([[-55729,1,0,0],[-25354,0,1,0],[-56771,0,0,1]],dtype=np.int64)
FULL=[
    ('scalar','21111','active'),('scalar','21111','radical'),
    (ST,'22220','full'),(ST,'22222','full'),(TF,'33111','full'),
    (TF,'33110','full'),(TF,'31111','full'),(ST,'31111','full')]


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    D=Q.DOC
    def p(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(q):return q.with_name(q.stem+'-ledger.json')
    ar=p('panel80_direct_completion');ca=ar.with_name(ar.stem+'-carry81.json')
    pre=p('panel80_missing_recovery'); scr=p('panel80_candidate_screen')
    assert tuple(map(N.W.digest,(ar,ca,pre,scr)))==(AUD81,CAR81,AUD,SCREEN)
    au,car,a0,s0=map(A.load,(ar,ca,pre,scr))
    assert (N.W.digest(lg(ar)),N.W.digest(lg(scr)))==(au['ledger'],s0['ledger'])
    d,sc=map(A.load,(lg(ar),lg(scr)))
    assert au['chosen_natural_projection']==[34694,2737,12251,51814] and au['natural_unit81']==16507
    assert au['carry81_sha256']==CAR81 and d['gain_rank']==1 and len(d['tested_indices'])==27
    g=car['carried_basis']
    piv=list(map(tuple,g['kernel_pivots']))
    G=np.array(g['corrected_kernel_square'],dtype=np.int64)
    assert J.determinant(G,P)*8949%P==16507
    old_W=np.column_stack((-np.array(a0['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    W=A3@old_W%P
    rho=A3@np.array(a0['natural_rows_80_to_83_residual'],dtype=np.int64)%P
    assert not (A3@au['chosen_natural_projection']%P).any()
    assert rho.tolist()==[49903,53691,42927]==au['residual_rows_81_to_83']
    raw={tuple(k):v[:] for k,v in g['raw_cache']}
    initial={k:v[:] for k,v in raw.items()}
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    def arr(k):return raw.get(k,[None]*42)
    def ready(k):return all(v is not None for v in arr(k))
    def coef(k):return T[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def alltop(k):return all(ready(tops[i]) for i in np.flatnonzero(coef(k)))
    def corr(k):
        q=np.array(arr(k),dtype=np.int64)
        for i in np.flatnonzero(coef(k)):
            q=(q-int(coef(k)[i])*np.array(arr(tops[i]),dtype=np.int64))%P
        return q
    actual=np.array([corr(k) for k in piv],dtype=np.int64).T
    assert np.array_equal(actual[:39],G) and not (W@actual%P).any()
    K=actual[39:]
    assert np.array_equal(W,np.column_stack((-K@Q.T.inverse(G),np.eye(3,dtype=np.int64)))%P)
    seen={tuple(t['id']) for t in sc['attempts']}
    assert len(seen)==59 and all(not (A3@t['natural']%P).any() for t in sc['attempts'])
    direct=[k for k in ids if k[0]==ST and k not in seen and k not in tops and k not in piv and alltop(k)]
    assert len(direct)==22
    joined=[dict(id=k,natural=(W@corr(k)%P).tolist()) for k in direct if ready(k)]
    word,y=inputs()
    lit=[word[i] for i in range(42,84)]
    rd=Dual(lit,W,lambda _:None,check_left=False).reader
    sf,*_=rd.high('scalar','21111')
    direct_pp=N.E.packets(sf,lit)
    active=Q.packets(sf,True,lit); radical=Q.packets(sf,False,lit)
    out=dict(schema='p05-d9-panel81-three-row-v1',parent=AUD81,carry=CAR81,target_sha256=TARGET,
             chart_sha256=B.CHART,prime=P,start=81,stop=84,old_unit=16507,cap=Q.CAP,residual=rho.tolist(),
             projection_update=A3.tolist(),old_pivot_zero=True,retired_56_direct_two_form=True,
             prior_59_zeros_transported=True,new_top_readable_direct=direct,completed_cache_joins=joined,
             top_vectors_now_complete=sum(ready(k) for k in tops),full_quadric_preflight=[],direct_preflight=[],
             measured_cells=[],frames=[],attempts=[],blockers=[],panel_passed_by_unit=False)
    gain=[]
    tested=set()
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        f=x.out.with_suffix('.tmp')
        f.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');f.replace(x.out)
    def record(k):
        assert k not in tested and ready(k) and alltop(k)
        c0=corr(k)
        r0=W@c0%P
        a=dict(id=k,natural=r0.tolist(),raw_projection=(W@np.array(arr(k))%P).tolist(),
               raw=arr(k),corrected=c0.tolist(),top_ids=[tops[j] for j in np.flatnonzero(coef(k))])
        H=np.column_stack([g[0] for g in gain]+[r0])
        if Q.B.minor(H)['rank']>len(gain):
            gain.append((r0,c0,k))
            a['independent_gain']=True
        tested.add(k)
        out['attempts'].append(a)
        save()
    # Cache-only joins are evaluated before any physical contraction.
    for q in joined:record(q['id'])
    save()
    profiles={'active':active,'radical':radical,'full':active+radical}
    def wcost(h,p):
        return sum(weight_multiplicity(tuple(map(int,h)),r[2])*(len(r[3])+len(r[4])) for r in p)
    allowed=[]
    for typ,lab,mode in FULL:
        try:
            f,lo,hi,n=rd.high(typ,lab)
            ks=[(typ,lab,i,j,mode) for i in range(len(lo)) for j in range(len(hi))
                if (typ,lab,i,j,mode) not in piv and (typ,lab,i,j,mode) not in seen]
            assert ks
            s1=wcost(lab,profiles[mode])
            s2=sum(wcost(lab,fold(profiles[mode],a,j)) for j,a in enumerate(W))
            out['full_quadric_preflight'].append(dict(type=typ,highest=lab,mode=mode,ids=ks,
                     literal_proxy=s1,folded_proxy=s2,score_per_fresh=min(s1,s2)/len(ks),
                     bound_normalization=n,no_physical_read=True))
            allowed.append((min(s1,s2)/len(ks),typ,lab,mode,ks))
        except ERRORS as e:
            out['full_quadric_preflight'].append(dict(type=typ,highest=lab,mode=mode,blocker=repr(e)))
    bank=defaultdict(list)
    for k in direct:
        if k not in tested:bank[k[:2]].append(k)
    for (_,h),ks in bank.items():
        c=wcost(h,direct_pp)
        out['direct_preflight'].append(dict(highest=h,ids=ks,literal_proxy=c,score_per_fresh=c/len(ks)))
    assert allowed
    s,ty,la,mod,ks=min(allowed,key=lambda u:u[0])
    assert (ty,la,mod)==('scalar','21111','active')
    out['selected_distinct_full_quadric']=dict(ids=ks,score_per_fresh=s)
    save()

    def read_group(ks,mode):
        typ,lab=ks[0][:2]
        f,lo,hi,n=rd.high(typ,lab)
        js=sorted({j for k in ks for j in range(42,84) if arr(k)[j-42] is None})
        if not js:
            for k in ks:
                if k not in tested:record(k)
            return
        p0=direct_pp if mode=='direct' else profiles[mode]
        ii={j:i for i,j in enumerate(js)}
        pp=[(ii[r+42],w,w0,q,e,c) for r,w,w0,q,e,c in p0 if r+42 in ii]
        assert sum(len(a[3])+len(a[4]) for a in pp)<2_000_000
        h=tuple(map(int,lab))
        z,src=compress(pp,h,emit=True,nrows=len(js),work_cap=Q.CAP)
        prep=sum(z['arithmetic_work'])
        base=[(0,w,w,dict(q),{},()) for w,q,_ in src]
        plan=Q.FactoredPlan(f,h,{p[2] for p in base})
        bands=defaultdict(list)
        for k in ks:bands[k[3]].append(k)
        rec=dict(type=typ,highest=lab,mode=mode,rows=js,prep=prep,normalization=n,
                 packet_sha256=z['compressed_packet_digest'],right=[],left=[])
        out['frames'].append(rec);save()
        for j,group in bands.items():
            try:
                if typ=='scalar':
                    r,q=Q.scalar_right(f,plan,hi[j],base,Q.CAP-prep)
                    norm=0
                    for a,c in hi[j].items():
                        d=[f.geo['weyl_spin'][i] for i in a]
                        key=(*sorted(i for i,c in d[:3]),d[3][0])
                        s0,u0=f.F.Rdual(key)
                        norm+=c*u0*prod(c for _,c in d)*hi[j].get(s0,0)
                    norm%=P
                    assert norm*q['norm_inverse']%P==1
                    q['literal_native_norm']=norm
                else:
                    assert mode=='direct' and typ==ST
                    r,q=B.factored_read_right(f,plan,hi[j],base,Q.CAP-prep,weyl_form=B.S.weyl)
                    assert q['full_highest_norm']==n['copy_normalization']['unit_pivots'][j]
                cost=prep+q['moves']
                rec['right'].append(dict(copy=j,proof=q,base_charge=cost));save()
                for pos,i in enumerate(js):
                    todo=[k for k in group if arr(k)[i-42] is None]
                    if not todo:continue
                    pk=[(0,w,w,{},dict(e[pos]),()) for w,q,e in src]
                    rhs={j:{p:v for p,v in a.items() if pk[p][4]} for j,a in r.items()}
                    yy,ll=left_transpose(f,plan,[lo[k[2]] for k in todo],pk,{j:a for j,a in rhs.items() if a},Q.CAP-cost)
                    assert cost+ll['moves']<=Q.CAP
                    for k,c in zip(todo,yy,strict=True):
                        v=raw.setdefault(k,[None]*42)
                        assert v[i-42] is None and initial.get(k,[None]*42)[i-42] is None
                        v[i-42]=c
                        out['measured_cells'].append(dict(id=k,row=i,value=c,charged=cost+ll['moves']))
                    rec['left'].append(dict(copy=j,row=i,keys=todo,proof=ll))
                    save()
                for k in group:
                    assert ready(k)
                    if k not in tested:record(k)
                    if len(gain)==3:return
            except ERRORS as e:
                out['blockers'].append(dict(highest=lab,mode=mode,right=j,detail=repr(e),missing=[
                    (k,j) for k in group for j in js if arr(k)[j-42] is None]))
                save()
    # One selected genuinely new full-quadric block; interleave its turn
    # among direct blocks by the same natural packet/coverage proxy.
    tasks=[(x['score_per_fresh'],'direct',x['ids']) for x in out['direct_preflight']]+[(s,mod,ks)]
    tasks.sort(key=lambda x:(x[0],x[1],x[2][0]))
    out['execution_order']=[(m,ks0) for _,m,ks0 in tasks]
    save()
    for _,mode,ids0 in tasks:
        if len(gain)==3:break
        try:read_group(ids0,mode)
        except ERRORS as e:
            out['blockers'].append(dict(ids=ids0,mode=mode,detail=repr(e),stage='preflight'))
            save()
    C=np.column_stack([g[0] for g in gain]) if gain else np.zeros((3,0),dtype=np.int64)
    m=Q.B.minor(C)
    out.update(gain_ids=[a[2] for a in gain],gain_rank=len(gain),natural_gain_matrix=C.tolist(),
               augmented_rank=Q.B.minor(np.column_stack((C,rho)))['rank'],
               unfinished=[k for k in direct+ks if k not in tested])
    if gain:
        r0=sorted(m['rows']);v=J.determinant(C[np.ix_(r0,m['cols'])],P)
        assert v
        out['natural_subminor']=dict(rows=[81+j for j in r0],det=v,unit=16507*v%P,
                 ids=[gain[j][2] for j in m['cols']])
    if len(gain)==3:
        E=np.column_stack([g[1] for g in gain])
        M=np.column_stack((actual,E))
        ck=Q.T.inverse(C)@rho%P
        delta=np.r_[(-Q.T.inverse(G)@E[:39]@ck)%P,ck]
        assert np.array_equal(M@delta%P,np.r_[np.zeros(39,dtype=np.int64),rho])
        keys=piv+[t[2] for t in gain]
        dt=np.array([coef(k) for k in keys],dtype=np.int64).T@delta%P
        b=(np.array(g['btop'])-dt)%P
        c1=(np.r_[g['kernel_coefficients'],[0]*3]+delta)%P
        for i in np.flatnonzero(dt):assert ready(tops[i])
        dq=sum((int(z)*np.array(arr(k)[39:]) for k,z in zip(keys,delta,strict=True) if z),
               start=np.zeros(3,dtype=np.int64))
        dq-=sum((int(z)*np.array(arr(k)[39:]) for k,z in zip(tops,dt,strict=True) if z),
               start=np.zeros(3,dtype=np.int64))
        assert np.array_equal(dq%P,rho) and np.array_equal((y[81:84]-rho+dq)%P,y[81:84])
        unit=out['natural_subminor']['unit']
        assert J.determinant(M,P)*8949%P==unit
        out.update(panel_passed_by_unit=True,combined_unit=unit,all_new_rows_substituted=True,
                   carried_basis=dict(unit=unit,btop=b.tolist(),kernel_coefficients=c1.tolist(),
                   corrected_kernel_square=M.tolist(),kernel_pivots=keys,raw_cache=list(raw.items())))
    save()


if __name__=='__main__':
    main()
