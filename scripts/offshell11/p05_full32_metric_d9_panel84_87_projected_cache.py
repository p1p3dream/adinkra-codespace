#!/usr/bin/env python3
"""Use complete cached prefixes and only fresh 84..87 cells for projected reads."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import A,B,N,P,Q,J,B8,Dual,inputs,ERRORS
from p05_full32_metric_d9_panel83_grouped_cache import sha,d9
from p05_full32_metric_d9_disjoint_panels import Panel

CROSS='4f66d3fa75d8d86c7835dc4bbd205172a1a596bf23b46c8070bbe62c4fc20dc5'


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--after',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    p=A.load(x.carry)
    f=d9('panel84_87_grouped_resume')
    a=A.load(f)
    assert sha(f)==CROSS and a['carry']==sha(x.carry) and a['old_all_84_columns_on_new_rows_verified']
    assert a['projected_target']==[38958,26910,20416,17995]
    words,y=inputs()
    tops=list(map(tuple,p['top_ids'])); piv=list(map(tuple,p['kernel_ids']))
    U=np.array(p['top_matrix'],dtype=np.int64)
    G=np.array(p['corrected_kernel'],dtype=np.int64)
    tau=np.array(p['tau'],dtype=np.int64)
    assert J.determinant(G,P)*J.determinant(U,P)%P==52470 and p['verified_product']==y[:84].tolist()
    raw={tuple(k):{j:v for j,v in enumerate(vals,42) if v is not None} for k,vals in p['raw_cache']}
    for k,vals in a['rows84_87_cache']:
        raw.setdefault(tuple(k),{}).update(zip(range(84,88),vals,strict=True))
    rows=list(range(84,88)); wl=[words[i] for i in rows]
    def ar(k,rr):return np.array([raw[k][i] for i in rr],dtype=np.int64)
    R=np.array([ar(k,range(42,88)) for k in tops],dtype=np.int64).T
    E0=np.array([ar(k,range(42,88)) for k in piv],dtype=np.int64).T
    B0=(E0-R@tau)%P
    assert np.array_equal(B0[:42],G)
    L=B0[42:]@Q.T.inverse(G)%P
    assert np.array_equal(L,a['prefix_eliminator'])
    b0=Q.T.inverse(U)@y[:42]%P
    residual=(y[84:88]-R[42:]@b0-B0[42:]@np.array(p['kernel_coefficients']))%P
    assert residual.tolist()==a['projected_target']
    out=dict(schema='p05-d9-panel84-87-projected-cached-prefix-v1',parent=CROSS,prior_carry=sha(x.carry),
         old_unit=52470,prime=P,cap=Q.CAP,rows=rows,target=residual.tolist(),attempts=[],literal_reads=[],
         natural_prefix_preserved=True,top_source_not_replayed=True,max_fresh_candidates=18 if x.after else 12)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    def cp(z):
        out['literal_reads'].append(z)
        save()
    save()
    Pn=Panel(words,84,88,raw,cp)
    ids,ip,Tc,_=N.top_system()
    ids=list(ids)
    pool=[k for k,q in raw.items() if k not in tops and k not in piv and all(i in q for i in range(42,84))
            and k[0] in ('scalar','two_form','symmetric_traceless') and (len(k)==5 or k in ids)]
    assert len(pool)==117
    f,*_=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader.high('scalar','21111')
    packs={'direct':N.E.packets(f,wl),'active':Q.packets(f,True,wl),'radical':Q.packets(f,False,wl)}
    packs['full']=packs['active']+packs['radical']
    group=defaultdict(list)
    for k in pool:group[(k[0],k[1],k[4] if len(k)==5 else 'direct')].append(k)
    def price(tag):
        _,h,m=tag
        h0=tuple(map(int,h))
        return sum(B8.weight_multiplicity(h0,p[2])*(len(p[3])+len(p[4])) for p in packs[m])
    queue=sorted(pool,key=lambda k:(price((k[0],k[1],k[4] if len(k)==5 else 'direct')),k))
    out['candidate_inventory_size']=len(queue)
    good=[]
    if x.after:
        z=A.load(x.after)
        assert z['parent']==CROSS and 'natural_88_minor' not in z and z['tested_rank']==0
        prior={tuple(v['id']) for v in z['attempts']}
        for v in z['attempts']:
            if 'raw_new' in v:
                k=tuple(v['id'])
                assert not any(i in raw[k] for i in rows)
                raw[k].update(zip(rows,v['raw_new'],strict=True))
        # Prefer different highest families across the first batch round;
        # remaining candidates from one family do not crowd out new modes.
        pending=defaultdict(list)
        for k in queue:
            if k not in prior:pending[(k[0],k[1],k[4] if len(k)==5 else 'direct')].append(k)
        queues=list(pending.values())
        queue=[g[j] for j in range(max(map(len,queues))) for g in queues if j<len(g)]
        out.update(prior_projected_batch=sha(x.after),prior_completed=len([t for t in z['attempts'] if 'raw_new' in t]),
                   no_same_id_replay=True,prior_parked_ids=[t['id'] for t in z['attempts'] if 'blocker' in t])
    save()
    for k in queue[:out['max_fresh_candidates']]:
        d=dict(id=k,mode=k[4] if len(k)==5 else 'direct')
        out['attempts'].append(d)
        try:
            Pn.read_indices(k,rows)
            t=Tc[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
            values=(ar(k,range(42,88))-R@t)%P
            v=(values[42:]-L@values[:42])%P
            d.update(raw_new=ar(k,rows).tolist(),used_saved_prefix=True,top_terms=t.tolist(),projected=v.tolist())
            M=np.array([a0[0] for a0 in good]+[v],dtype=np.int64).T
            jj=Q.B.minor(M)
            if jj['rank']>len(good):
                good.append((v,k,t,values))
                d['independent_gain']=True
        except ERRORS as ex:
            d['blocker']=repr(ex)
        save()
        if len(good)==4:break
    M=np.array([a0[0] for a0 in good],dtype=np.int64).reshape(-1,4).T
    out.update(tested_rank=len(good),augmented_rank=Q.B.minor(np.column_stack((M,residual)))['rank'])
    if len(good)==4:
        z=J.determinant(M,P)
        assert z
        H=np.column_stack((B0,*[q[3] for q in good]))
        assert J.determinant(H,P)*8949%P==52470*z%P
        tk=np.column_stack((tau,*[q[2] for q in good]))
        rawkern=np.column_stack((E0,*[ar(q[1],range(42,88)) for q in good]))
        assert np.array_equal((rawkern-R@tk)%P,H)
        C=np.block([[U,U@tk%P],[R,rawkern]])
        c=Q.T.inverse(H)@(y[42:88]-R@b0)%P
        x0=(b0-tk@c)%P
        assert np.array_equal(C@np.r_[x0,c]%P,y[:88])
        assert J.determinant(C,P)==52470*z%P
        out.update(natural_88_minor=52470*z%P,new_4_schur_det=z,common_substitution_verified=True,
            carry=dict(top_ids=tops,kernel_ids=piv+[q[1] for q in good],tau=tk.tolist(),
                       corrected_kernel_square=H.tolist(),top_matrix=U.tolist(),btop=x0.tolist(),
                       kernel_coefficients=c.tolist(),raw_cache=[(k,[v.get(i) for i in range(42,88)]) for k,v in raw.items()],
                       target_product=(C@np.r_[x0,c]%P).tolist()))
    save()


if __name__=='__main__':
    main()
