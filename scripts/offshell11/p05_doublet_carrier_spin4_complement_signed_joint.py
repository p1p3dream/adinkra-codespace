"""Combine accepted signed H33 bounds with the frozen shared spectator screen."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json

from p05_doublet_carrier_spin4_returns import read,root

ORDER=((1,1),(1,3),(2,2),(2,4),(3,1),(3,3),(4,2))


def ceildiv(a,b):
    return -(-a//b)


def possible(v,m):
    n=[b-a for a,b in zip(v,m)]
    ph=max(0,ceildiv(10-n[0],9),ceildiv(9-v[1],3),ceildiv(9-v[4],3))
    nh=max(0,ceildiv(6-v[0],9),ceildiv(5-n[1],3),ceildiv(5-n[4],3))
    for p,q in product(range(v[5]+1),range(n[5]+1)):
        same=(p+q>0 and v[0]>=6-9*q and n[0]>=10-9*p and
              all(v[j]>=9-3*p and n[j]>=5-3*q for j in (1,4)))
        assert same==(p+q>0 and p>=ph and q>=nh)
    return ph,nh,v[5],n[5]


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--allocations',required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_spin4_complement_spectator-20261202.json',
             '46d30d23057d1e0f4713f0dd11529bba274c34d2b0e5eb71cabbddb3745229c4')
    z,hz=read('p05_doublet_carrier_spin4_complement_spectator_allocations-20261202.json',r['shared_allocation_sha256'])
    q,hq=read('p05_doublet_carrier_spin4_complement_joint_transfer_require33-20261202.json',
             '2a1e47ed05afe026ecea3c38f1c5ff6c345221dc36ad8d830347e66bd24184c2')
    assert q['fixed_minors_exclude_33_zero_for_all_three']
    assert tuple(map(tuple,r['type_order']))==tuple(map(tuple,z['type_order']))==ORDER
    p0=root().parents[2]/'scripts/offshell11/p05_six_h33_signed_transfer.py'
    src=sha256(p0.read_bytes()).hexdigest()
    out=[];data=[]
    for c,(rr,w) in enumerate(zip(r['rosters'],z['rosters'])):
        assert rr['c']==w['c']==c
        ncap=rr['roster_multiplicities']
        nold=rr['feasible_count']
        assert nold==len(w['positive_allocations'])
        keep=[];hist=Counter()
        allfull=0
        for v in w['positive_allocations']:
            pmin,nmin,pmax,nmax=possible(v,ncap)
            if pmin>pmax or nmin>nmax or pmax+nmax==0:continue
            temp=[(p,n) for p,n in product(range(pmin,pmax+1),range(nmin,nmax+1)) if p+n>0]
            if not temp:continue
            assert all(p+n<=7-c for p,n in temp)
            for k in temp:hist[k]+=1
            allfull+=int((pmax,nmax) in temp)
            keep.append([v,pmin,nmin])
        assert keep and hist
        t=dict(c=c,prior_allocation_count=nold,compatible_allocation_count=len(keep),
               allocations_also_admitting_full_33_rank=allfull,
               joint_allocation_H33_inertia_count=sum(hist.values()),
               all_H33_inertias=[[p,n,k] for (p,n),k in sorted(hist.items())],
               min_rank_H33=min(p+n for p,n in hist),min_positive_H33=min(p for p,n in hist),
               min_negative_H33=min(n for p,n in hist),
               positive_complement_ranges=[[min(a[0][j] for a in keep),max(a[0][j] for a in keep)] for j in range(7)],
               example=dict(positive_complement=keep[0][0],minimum_H33_positive=keep[0][1],minimum_H33_negative=keep[0][2]))
        out.append(t)
        data.append(dict(c=c,roster_multiplicities=ncap,
                         allocations_with_min_H33_indices=keep))
    enc=json.dumps(dict(type_order=ORDER,
        row_schema='[positive complement allocation, min p_H33, min n_H33]; the upper bounds are p_33,n_33; omit (0,0)',
        rosters=data),separators=(',',':'))+'\n'
    report=dict(schema='p05-six-complement-joint-spectator-signed-H33-screen-v1',
                spectator_receipt_sha256=h,spectator_allocations_sha256=hz,
                mandatory_H33_receipt_sha256=hq,accepted_signed_transfer_checker_sha256=src,
                signed_bounds=['p11 >= 6-9*nH','n11 >= 10-9*pH','p13,p31 >= 9-3*pH','n13,n31 >= 5-3*nH'],
                same_signature_allocation_both_chiralities=True,rosters=out,
                filtered_allocations_sha256=sha256(enc.encode()).hexdigest(),
                scope='necessary joint screen only; no Choi replay, no factorization or full allocation realization')
    with open(a.out,'w') as f:json.dump(report,f,indent=2);f.write('\n')
    with open(a.allocations,'w') as f:f.write(enc)


if __name__=='__main__':main()
