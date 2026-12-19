#!/usr/bin/env python3
"""Screen sparse two-form cancellations of the unread top rows on 80..83."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_screen_panel80 import A,B,N,P,Q,J,AUD,PANEL,CARRY,TARGET,ERRORS,Dual,U,compress,fold,inputs
from p05_full32_metric_b8_traceless_block import weight_multiplicity
from p05_full32_metric_b8_traceless_shapovalov import projection_form
from p05_full32_metric_d9_schur_continuation import mix
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

SCREEN='1fb89c25495d1cc5c34e713ded405dbf38d2bf3d20a48e905a5f158b6c0b2951'
MAX_TRIALS=5


def nullspace(H):
    a=np.array(H,dtype=np.int64)
    piv=[]
    for j in range(a.shape[1]):
        n=len(piv)
        u=next((i for i in range(n,a.shape[0]) if a[i,j]),None)
        if u is None:continue
        a[[n,u]]=a[[u,n]]
        a[n]=(a[n]*pow(int(a[n,j]),-1,P))%P
        for i in range(a.shape[0]):
            if i!=n and a[i,j]:a[i]=(a[i]-a[i,j]*a[n])%P
        piv.append(j)
        if len(piv)==a.shape[0]:break
    free=[j for j in range(a.shape[1]) if j not in piv]
    V=np.zeros((a.shape[1],len(free)),dtype=np.int64)
    V[free]=np.eye(len(free),dtype=np.int64)
    V[piv]=(-a[:len(piv),free])%P
    assert not (np.array(H,dtype=np.int64)@V%P).any()
    return V,piv


def main():
    pa=ArgumentParser(description=__doc__)
    pa.add_argument('out',type=Path)
    aa=pa.parse_args()
    assert not aa.out.exists()
    st=monotonic()
    D=Q.DOC
    def p(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    p1=p('panel80_candidate_screen'); p2=p('panel80_missing_recovery'); old=lg(p('panel80_joint'))
    cp=lg(p('final80_direct')).with_name(p('final80_direct').stem+'-carry.json')
    assert tuple(map(N.W.digest,(p1,p2,old,cp)))==(SCREEN,AUD,PANEL,CARRY)
    a,b,o,ce=map(A.load,(p1,p2,old,cp))
    assert a['complete_candidates']==59 and a['candidate_rank']==0
    assert (N.W.digest(lg(p1)),N.W.digest(lg(p2)))==(a['ledger'],b['recovery'])
    reads,rec=map(A.load,(lg(p1),lg(p2)))
    raw={tuple(k):v[:] for k,v in o['raw_cache']}
    def put(k,i,x):
        d=raw.setdefault(tuple(k),[None]*42)
        assert d[i-42] is None
        d[i-42]=x
    for r in rec['new_kernel_cells']+reads['reads']:
        put(r['id'],r['row'],r['value'])
    for i,z in rec['row_results'].items():
        for r in z['top_scalar']:
            put(r['id'],int(i),r['raw'])
    ids,ip,C,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[k] for k in ip]
    def complete(k):return all(x is not None for x in raw.get(k,[None]*42))
    good=[j for j,k in enumerate(tops) if complete(k)]
    bad=[j for j in range(len(tops)) if j not in good]
    assert len(good)==7 and len(bad)==35
    G=np.array(ce['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(b['corrected_old_kernel_offblock'],dtype=np.int64)
    E=np.array(b['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-E,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(b['natural_rows_80_to_83_residual'],dtype=np.int64)
    # Weyl 40000 and the three direct two-form top pivots are
    # already coordinate pivots. Their corrected columns are tautologically
    # zero and using their unread raw values would not be a new direction.
    ignored=[k for k in tops if k[0] in ('two_form','weyl')]
    assert len(ignored)==4 and ('weyl','40000',0,0) in ignored
    gi=[i for i,k in enumerate(ids) if k[0] in ('two_form','weyl') and i not in ip]
    keys=[ids[i] for i in gi]
    M=C[np.ix_(bad,gi)]
    V,piv=nullspace(M)
    assert len(keys)==56 and len(piv)==33 and V.shape==(56,23)
    # Validate the sign, coefficient normalization and missing-row rule
    # with the previously checked 32111 matched column, without rereading it.
    ca=p('missing_q72'); ac=A.load(ca)
    assert N.W.digest(lg(ca))==ac['ledger']
    old_control=next(t for t in A.load(lg(ca))['cases'] if t['form']=='matched direct')
    ct=[(tuple(k),v) for k,v in old_control['terms']]
    cc=sum((int(v)*C[:,ix[k]] for k,v in ct),start=np.zeros(42,dtype=np.int64))%P
    assert not cc[bad].any() and not cc[old_control['cancelled_uncached_indices']].any()
    subold=[(tops[j],int(cc[j])) for j in np.flatnonzero(cc)]
    assert subold==[(tuple(t['id']),t['coefficient']) for t in old_control['top_correction']]
    assert (sum(x['raw']*y for x,(_,y) in zip(old_control['raw_reads'],ct,strict=True))
           -sum(x['coefficient']*x['q72'] for x in old_control['top_correction']))%P==old_control['q72']==0
    by=defaultdict(list)
    for j,k in enumerate(keys):by[k[1]].append(j)
    w,y=inputs()
    lit=[w[i] for i in range(42,84)]
    rd=Dual(lit,W,lambda _:None,check_left=False).reader
    f,*_=rd.high('two_form','31100')
    pp=N.E.packets(f,lit)
    fp=[q for i,v in enumerate(U@W%P) for q in fold(pp,v,i)]
    pf={}
    for lab in by:
        h=tuple(map(int,lab))
        fun=lambda pack:sum(weight_multiplicity(h,t[2])*(len(t[3])+len(t[4])) for t in pack)
        pf[lab]=(fun(pp),fun(fp))
    def terms(v):
        return tuple((j,int(x)) for j,x in enumerate(v) if x)
    def matrices(x):
        by0=defaultdict(list)
        for j,v in x:
            _,lab,ll,rr=keys[j]
            by0[lab].append((ll,rr,v))
        return {h:u for h,u in by0.items()}
    def weights(x):
        by0=matrices(x)
        scores=[]
        for lab,arr in sorted(by0.items()):
            S=np.zeros((1+max(i for i,j,_ in arr),1+max(j for i,j,_ in arr)),dtype=np.int64)
            for i,j,v in arr:S[i,j]=v
            rk=Q.B.minor(S)['rank']
            scores.append((lab,rk,pf[lab][0]*rk,pf[lab][1]*rk))
        return sum(j[2] for j in scores),sum(j[3] for j in scores),scores
    pool=set()
    for n in (1,2,3):
        for g in combinations(by,n):
            idx=sorted(j for lab in g for j in by[lab])
            v,_=nullspace(M[:,idx])
            for x in v.T:
                z=np.zeros(len(keys),dtype=np.int64)
                z[idx]=x
                pool.add(terms(z))
    all_sparse=sorted(pool,key=lambda x:(weights(x)[0],len(x),x))
    chosen=[]; Z=np.zeros((56,0),dtype=np.int64)
    for x in all_sparse:
        v=np.zeros(len(keys),dtype=np.int64)
        for j,r in x:v[j]=r
        assert not (M@v%P).any()
        J1=np.column_stack((Z,v))
        if Q.B.minor(J1)['rank']>len(chosen):
            chosen.append(x); Z=J1
        if len(chosen)==MAX_TRIALS:break
    assert len(chosen)==5
    def idterms(x):return [(keys[j],v) for j,v in x]
    out=dict(schema='p05-d9-panel80-matched-v1',previous=SCREEN,parent=AUD,carry=CARRY,target_sha256=TARGET,
             chart_sha256=B.CHART,prime=P,old_unit=27220,start=80,stop=84,residual=rho.tolist(),
             panel_passed_by_unit=False,unchanged_cap=Q.CAP,top_minor_unit=8949,
             archived_ids=keys,coordinate_top_columns_omitted=ignored,missing_top_ids=[tops[j] for j in bad],
             available_top_ids=[tops[j] for j in good],unread_top_matrix=M.tolist(),matrix_rank=len(piv),
             matrix_kernel_basis=V.tolist(),matrix_rank_cols=piv,
             historic_match=dict(source=N.W.digest(lg(ca)),terms=ct,available_subtractions=subold,archived_q72=0),
             control_old_pivots_zero=True,coefficients_lift_as_integers=True,cancellation_claim='modulo 65521 only',
             sparse_search_max_frames=3,weight_profiles=pf,
             all_sparse_circuits=[dict(terms=idterms(z),cost=weights(z)) for z in all_sparse],
             chosen=[dict(terms=idterms(z),cost=weights(z)) for z in chosen],trials=[],frame_preflights=[],
             no_prior_candidate_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        x=aa.out.with_suffix('.tmp')
        x.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        x.replace(aa.out)
    save()
    frames={}
    def frame(lab):
        if lab not in frames:
            f0,lo,hi,n=rd.high('two_form',lab)
            h=tuple(map(int,lab))
            stat,s=compress(pp,h,emit=True,nrows=42,work_cap=Q.CAP)
            prep=sum(stat['arithmetic_work'])
            pk=[(0,w,w,dict(q),{},()) for w,q,e in s]
            plan=Q.FactoredPlan(f0,h,{a[2] for a in pk})
            norm=n['copy_normalization']['unit_norms']
            assert all(norm) and len(norm)==len(hi)
            seen=[projection_form(f0,v,B.S.weyl(f0,v)) for v in hi]
            assert seen==norm
            out['frame_preflights'].append(dict(highest=lab,unit_norms=norm,prep=prep,
                   normalization=n,packet_sha256=stat['compressed_packet_digest'],packets=len(pk)))
            frames[lab]=f0,lo,hi,n,prep,pk,s,plan,norm
            save()
        return frames[lab]
    results={}
    gain=[]
    for j,x in enumerate(chosen):
        t=dict(index=j,terms=idterms(x),weighted_cost=weights(x),factors=[])
        out['trials'].append(t)
        save()
        v=np.zeros((len(keys),),dtype=np.int64)
        for i,g in x:v[i]=g
        taus=C[:,gi]@v%P
        assert not taus[bad].any()
        t['available_top_correction']=[(tops[i],int(taus[i])) for i in good if taus[i]]
        stage=None
        try:
            tot=np.zeros(42,dtype=np.int64)
            for lab,q in sorted(matrices(x).items()):
                stage=lab
                f0,lo,hi,n,prep,pk,s,pl,norm=frame(lab)
                mat=np.zeros((len(lo),len(hi)),dtype=np.int64)
                for i,k,g in q:mat[i,k]=g
                mi=Q.B.minor(mat)
                ls,rs=mi['rows'],mi['cols']
                Cm=mat[:,rs]
                Dm=Q.T.inverse(mat[np.ix_(ls,rs)])@mat[ls]%P
                assert np.array_equal(Cm@Dm%P,mat)
                for k,(u,v0) in enumerate(zip(Cm.T,Dm,strict=True)):
                    stage=(lab,k)
                    key=(lab,tuple(u),tuple(v0))
                    if key not in results:
                        lo0=mix(lo,u)
                        hi0=mix(hi,[int(g)*pow(d,-1,P)%P for g,d in zip(v0,norm,strict=True)])
                        right,proof=B.factored_read_right(f0,pl,hi0,pk,Q.CAP-prep,
                                                        normalization=1,weyl_form=B.S.weyl)
                        assert proof['full_highest_norm']==1
                        price=prep+proof['moves']
                        vals=[]; met=[]
                        for pos in range(42):
                            packets=[(0,w,w,{},dict(e[pos]),()) for w,_,e in s]
                            acts={j:{p:v for p,v in aa.items() if packets[p][4]} for j,aa in right.items()}
                            val,me=left_transpose(f0,pl,[lo0],packets,{j:v for j,v in acts.items() if v},Q.CAP-price)
                            assert price+me['moves']<=Q.CAP
                            vals.append(val[0]); met.append(me['moves'])
                        results[key]=dict(highest=lab,A=u.tolist(),B=v0.tolist(),unit_norms=norm,
                                          right=proof,values=vals,max_transaction=price+max(met),left_moves=met)
                    t['factors'].append(results[key])
                    tot=(tot+results[key]['values'])%P
                    save()
            corr=tot.copy()
            for k,v0 in t['available_top_correction']:
                corr=(corr-v0*np.asarray(raw[k],dtype=np.int64))%P
            dst=W@corr%P
            if Q.B.minor(np.column_stack([g[0] for g in gain]+[dst]))['rank']>len(gain):
                gain.append((dst,corr,j))
                t['independent_gain']=True
            t.update(raw=tot.tolist(),corrected=corr.tolist(),natural=dst.tolist(),transformed=(U@dst%P).tolist())
            save()
            if len(gain)==4:break
        except ERRORS as e:
            t['blocker']=dict(stage=stage,error=repr(e))
            save()
    H=np.column_stack([u[0] for u in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    out.update(gain_ids=[j for _,_,j in gain],natural_gain_matrix=H.tolist(),gain_rank=len(gain),
               augmented_rank=Q.B.minor(np.column_stack((H,rho)))['rank'],
               completed_trials=sum('natural' in t for t in out['trials']))
    if len(gain)==4:
        M84=np.column_stack([np.vstack((G,K))]+[g[1] for g in gain])
        # Weighted coordinates already combine the genuine originals.
        # The unavailable top responses vanish modulo p in these columns.
        de=J.determinant(H,P)
        co=Q.T.inverse(H)@rho%P
        unit=27220*de%P
        assert J.determinant(M84,P)*8949%P==unit and np.array_equal(H@co%P,rho)
        out.update(panel_passed_by_unit=True,unit84=unit,panel_unit=de,coefficient=co.tolist(),
                   natural_bottom_square=M84.tolist(),certified_rows=list(range(84)))
    else:
        # Option for a later screen, not a second contraction. The old
        # final-77 read of this column is not assumed on this new panel.
        qk=('two_form','31100',0,1,'full')
        assert qk not in {tuple(t['id']) for t in reads['attempts']}
        qp=Q.packets(f,True,lit)+Q.packets(f,False,lit)
        h=(3,1,1,0,0)
        folded=[p for j,u in enumerate(U@W%P) for p in fold(qp,u,j)]
        proxy=lambda vals:sum(weight_multiplicity(h,t[2])*(len(t[3])+len(t[4])) for t in vals)
        out.update(bounded_scope=True,next_full_quadric_preflight=dict(id=qk,natural_packet_proxy=proxy(qp),
                     specified_folded_packet_proxy=proxy(folded),not_an_attempt=True))
    save()


if __name__=='__main__':
    main()
