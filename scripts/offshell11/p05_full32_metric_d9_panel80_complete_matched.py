#!/usr/bin/env python3
"""Read the three unused sparse circuits, then cost and test a complement."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel80_matched import (
    A,B,N,P,Q,J,AUD,PANEL,CARRY,TARGET,ERRORS,Dual,U,compress,fold,inputs,
    projection_form,mix,left_transpose,nullspace)

MATCH='cc5cfbd41fc8e597dda7bb65361aebe2c44d38008f072f43063621038acaa5d8'


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    D=Q.DOC
    def doc(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def ledger(p):return p.with_name(p.stem+'-ledger.json')
    a=doc('panel80_matched')
    b=doc('panel80_missing_recovery')
    orig=ledger(doc('panel80_joint'))
    c=doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')
    assert tuple(map(N.W.digest,(a,b,orig,c)))==(MATCH,AUD,PANEL,CARRY)
    ad,bd,od,cd=map(A.load,(a,b,orig,c))
    assert (N.W.digest(ledger(a)),N.W.digest(ledger(b)))==(ad['ledger'],bd['recovery'])
    old,rec=map(A.load,(ledger(a),ledger(b)))
    assert old['gain_rank']==0 and len(old['trials'])==5 and old['completed_trials']==5
    assert all(t['natural']==[0]*4 for t in old['trials'])
    ids,ip,T,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[i] for i in ip]
    good=[tops.index(tuple(k)) for k in old['available_top_ids']]
    bad=[tops.index(tuple(k)) for k in old['missing_top_ids']]
    keys=list(map(tuple,old['archived_ids']))
    origcols=[ix[k] for k in keys]
    keyix={k:j for j,k in enumerate(keys)}
    M=T[np.ix_(bad,origcols)]
    ker=np.array(old['matrix_kernel_basis'],dtype=np.int64)
    assert M.tolist()==old['unread_top_matrix'] and not (M@ker%P).any()
    assert Q.B.minor(M)['rank']==33 and Q.B.minor(ker)['rank']==23
    def dense(terms):
        v=np.zeros(len(keys),dtype=np.int64)
        for k,t in terms:v[keyix[tuple(k)]]=t
        return v
    sc=old['all_sparse_circuits']
    allids=[dense(q['terms']) for q in sc]
    J8=np.column_stack(allids)
    assert len(sc)==8 and Q.B.minor(J8)['rank']==8 and not (M@J8%P).any()
    assert all(t['terms']==sc[j]['terms'] for j,t in enumerate(old['trials']))
    raw={tuple(k):v[:] for k,v in od['raw_cache']}
    for i,r in rec['row_results'].items():
        for u in r['top_scalar']:
            j=int(i)-42;k=tuple(u['id'])
            assert raw[k][j] is None
            raw[k][j]=u['raw']
    assert all(all(v is not None for v in raw[tops[j]]) for j in good)
    L=np.array(bd['old_row_elimination'],dtype=np.int64)
    G=np.array(cd['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(bd['corrected_old_kernel_offblock'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(bd['natural_rows_80_to_83_residual'],dtype=np.int64)
    w,y=inputs()
    lit=[w[i] for i in range(42,84)]
    rd=Dual(lit,W,lambda _:None,check_left=False).reader
    f,*_=rd.high('two_form','31100')
    ppm=N.E.packets(f,lit)
    pf=old['weight_profiles']
    out=dict(schema='p05-d9-panel80-complete-matched-v1',previous=MATCH,prior_ledger=N.W.digest(ledger(a)),
             parent=AUD,carry=CARRY,target_sha256=TARGET,chart_sha256=B.CHART,prime=P,old_unit=27220,
             start=80,stop=84,residual=rho.tolist(),unread_top_rank=33,unread_top_kernel_dimension=23,
             all_sparse_coefficient_rank=8,prior_completed_sparse_indices=list(range(5)),trials=[],
             frame_preflights=[],shared_left_transactions=[],cap=Q.CAP,original_top_unit=8949,
             coefficient_cancellation_modular_only=True,no_previously_completed_read_replay=True,
             panel_passed_by_unit=False)
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=x.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');q.replace(x.out)
    def weights(q):
        arr=group(q)
        du=[]
        for h,t in sorted(arr.items()):
            mat=np.zeros((1+max(i for i,j,_ in t),1+max(j for i,j,_ in t)),dtype=np.int64)
            for i,j,v in t:mat[i,j]=v
            k=Q.B.minor(mat)['rank']
            du.append((h,k,k*pf[h][0],k*pf[h][1]))
        return [sum(p[2] for p in du),sum(p[3] for p in du),du]
    def group(q):
        r=defaultdict(list)
        for (typ,h,i,j),c in q:
            assert typ=='two_form'
            r[h].append((i,j,c))
        return r
    frame_saved={b['highest']:b for b in old['frame_preflights']}
    fr={}
    cache={}
    def factor_key(lab,A0,B0):
        p0=next(int(a) for a in A0 if a)
        ai=pow(p0,-1,P)
        l=tuple(int(x)*ai%P for x in A0)
        r=tuple(int(x)*p0%P for x in B0)
        return lab,l,r
    for tr in old['trials']:
        for f0 in tr['factors']:
            h,t,u=factor_key(f0['highest'],f0['A'],f0['B'])
            key=(h,t,u)
            if key in cache:assert cache[key]['values']==f0['values']
            cache[key]=dict(highest=h,A=list(t),B=list(u),values=f0['values'],reused_from_old_trial=tr['index'])
    out['saved_factor_vectors_imported']=len(cache)
    def frame(h):
        if h not in fr:
            f,lo,hi,n=rd.high('two_form',h)
            R=tuple(map(int,h))
            z,s=compress(ppm,R,emit=True,nrows=42,work_cap=Q.CAP)
            prep=sum(z['arithmetic_work'])
            pp=[(0,w,w,dict(q),{},()) for w,q,_ in s]
            plan=Q.FactoredPlan(f,R,{p[2] for p in pp})
            norms=n['copy_normalization']['unit_norms']
            assert all(norms) and [projection_form(f,v,B.S.weyl(f,v)) for v in hi]==norms
            prof=dict(highest=h,normalization=n,unit_norms=norms,prep=prep,
                      packet_sha256=z['compressed_packet_digest'],packets=len(pp))
            if h in frame_saved:
                assert prof==frame_saved[h]
                prof['binding_matches_prior_preflight']=True
            out['frame_preflights'].append(prof)
            fr[h]=f,lo,hi,n,prep,pp,s,plan,norms
            save()
        return fr[h]
    def requests(terms):
        acc=[]
        for h,arr in sorted(group(terms).items()):
            f,lo,hi,n,prep,pp,s,plan,norms=frame(h)
            M0=np.zeros((len(lo),len(hi)),dtype=np.int64)
            for i,j,c in arr:M0[i,j]=c
            m=Q.B.minor(M0)
            i,j=m['rows'],m['cols']
            A0=M0[:,j];B0=Q.T.inverse(M0[np.ix_(i,j)])@M0[i]%P
            assert np.array_equal(A0@B0%P,M0)
            acc.extend(factor_key(h,a,b) for a,b in zip(A0.T,B0,strict=True))
        return acc
    def measure(req):
        tasks=defaultdict(list)
        for h,a,b in req:
            if (h,a,b) not in cache and b not in tasks[h,a]:
                tasks[h,a].append(b)
        for (h,a),rights in tasks.items():
            f,lo,hi,n,prep,pp,s,plan,norms=frame(h)
            lh=mix(lo,a)
            RH=[];meta=[];running=prep
            for b in rights:
                rh=mix(hi,[v*pow(z,-1,P)%P for v,z in zip(b,norms,strict=True)])
                rr,pf=B.factored_read_right(f,plan,rh,pp,Q.CAP-running,normalization=1,weyl_form=B.S.weyl)
                assert pf['full_highest_norm']==1
                running+=pf['moves']
                RH.append(rr);meta.append(pf)
            vals=[[] for _ in rights];left=[]
            # The two 32111 and two 32211 mixtures share each exterior
            # descent on each natural word, with separate dot weights.
            for j in range(42):
                pk=[(0,w,w,{},dict(e[j]),()) for w,_,e in s]
                ds0=[{n:{p:c for p,c in d.items() if pk[p][4]} for n,d in rr.items()} for rr in RH]
                ds=[{n:d for n,d in f0.items() if d} for f0 in ds0]
                if len(ds)==1:
                    z,ex=left_transpose(f,plan,[lh],pk,ds[0],Q.CAP-running)
                    assert running+ex['moves']<=Q.CAP
                else:
                    q,ex=B.C.compact_columns(f,plan,lh,pk,ds,1,Q.CAP-running)
                    z=[a0[0] for a0 in q]
                    assert running+ex['moves']<=Q.CAP
                for col,v in zip(vals,z,strict=True):col.append(v)
                left.append(ex['moves'])
            for b,ys,q in zip(rights,vals,meta,strict=True):
                cache[h,a,b]=dict(highest=h,A=list(a),B=list(b),values=ys,right=q,native_norms=norms)
            out['shared_left_transactions'].append(dict(highest=h,A=a,right_count=len(rights),
                  rights=rights,right_proofs=meta,left_moves=left,max_transaction=running+max(left)))
            save()
    gain=[]
    def run(entries):
        want=[]
        for label,t in entries:
            terms0=[(tuple(k),v) for k,v in t['terms']]
            z=dense(terms0)
            tau=T[:,origcols]@z%P
            assert not tau[bad].any()
            tr=dict(index=label,terms=t['terms'],cost=t['cost'],top=[(tops[j],int(tau[j])) for j in good if tau[j]])
            out['trials'].append(tr)
            sv=requests(terms0)
            want.append((tr,sv))
        save()
        try:
            measure([k for tr,pp in want for k in pp])
        except ERRORS as e:
            out['blocker']=dict(stage='shared weighted natural read',detail=repr(e))
        for tr,rs in want:
            if not all(k in cache for k in rs):continue
            tr['factors']=[cache[k] for k in rs]
            rr=sum((np.array(t['values'],dtype=np.int64) for t in tr['factors']),start=np.zeros(42,dtype=np.int64))%P
            z=rr.copy()
            for k,c in tr['top']:z=(z-c*np.array(raw[k],dtype=np.int64))%P
            u=W@z%P
            tr.update(raw=rr.tolist(),corrected=z.tolist(),projected_natural=u.tolist(),transformed=(U@u%P).tolist())
            if Q.B.minor(np.column_stack([a[0] for a in gain]+[u]))['rank']>len(gain):
                gain.append((u,z,tr['index']))
                tr['independent_gain']=True
        save()
    save()
    run([(j,sc[j]) for j in (5,6)])
    if 'blocker' not in out and not gain:
        run([(7,sc[7])])
    if 'blocker' not in out and not gain:
        assert len(out['trials'])==3 and all(t['projected_natural']==[0]*4 for t in out['trials'])
        by=defaultdict(list)
        for j,k in enumerate(keys):by[k[1]].append(j)
        support=set()
        def add(idx):
            B0,_=nullspace(M[:,idx])
            for q in B0.T:
                t=tuple((j,int(n)) for j,n in zip(idx,q,strict=True) if n)
                support.add(t)
        for ss in combinations(by,4):add(sorted(j for k in ss for j in by[k]))
        add(list(range(56)))
        def terms0(t):return [(keys[j],v) for j,v in t]
        pool=sorted(support,key=lambda t:(weights(terms0(t))[0],len(t),t))
        Bc=J8.copy()
        remain=[]
        for t in pool:
            m=np.zeros(len(keys),dtype=np.int64)
            for i,v in t:m[i]=v
            v=np.column_stack((Bc,m))
            if Q.B.minor(v)['rank']==v.shape[1]:
                Bc=v;remain.append(dict(terms=terms0(t),cost=weights(terms0(t)),coefficient_column=m.tolist()))
            if len(remain)==15:break
        assert len(remain)==15 and Q.B.minor(Bc)['rank']==23 and not (M@Bc%P).any()
        quad=old['next_full_quadric_preflight']
        out.update(sparsified_complement=remain,complement_method='greedy up-to-four-frame kernels plus full basis',
                   alternative_full_quadric=quad,
                   sparse_vs_quadric_cost=[remain[0]['cost'][0],quad['natural_packet_proxy']],completed_sparse_rank=8)
        assert remain[0]['cost'][0]<quad['natural_packet_proxy']
        save()
        run([('complement-0',remain[0])])
    H=np.column_stack([v[0] for v in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    out.update(gain_rank=len(gain),gains=[dict(index=j,natural=u.tolist(),corrected=c.tolist()) for u,c,j in gain],
               augmented_rank=Q.B.minor(np.column_stack((H,rho)))['rank'],
               completed_new_trials=sum('projected_natural' in t for t in out['trials']),
               full_quadric_not_launched=True)
    if gain:
        u=Q.B.minor(H)
        out['actual_natural_subminor']=dict(rows=[80+j for j in u['rows']],
                     trial_indices=[gain[j][2] for j in u['cols']],reduced_minor=u['determinant'],
                     genuine_natural_unit=27220*u['determinant']%P)
    save()


if __name__=='__main__':
    main()
