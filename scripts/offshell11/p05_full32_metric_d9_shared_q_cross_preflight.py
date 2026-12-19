#!/usr/bin/env python3
"""Preflight joint right-packet compression for the two unresolved crosses."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_triangular_73_75 import N,P,Q,Dual,inputs,old,PIVOT
from p05_full32_metric_b8_traceless_block import weight_multiplicity


def fingerprint(x):
    return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()


def compress(pp,h,*,emit=False,nrows=2,work_cap=None):
    """One normalized sparse q-basis per canonical weight; no descent."""
    data=defaultdict(dict)
    ext=defaultdict(dict)
    before=defaultdict(lambda:dict(packets=0,polynomial=0,exterior=[0]*nrows,weights=0))
    active={}
    mv=[0,0]
    limit=Q.CAP if work_cap is None else work_cap
    assert 0<limit<=Q.CAP
    def charge(i,n):
        mv[i]+=n
        if sum(mv)>limit:
            if work_cap is None:
                raise RuntimeError(('shared packet preflight cap',*mv))
            raise RuntimeError(('shared packet remaining-work cap',*mv,limit))
    for j,_,w,q,e,_ in pp:
        if w not in active:active[w]=1 if h is None else weight_multiplicity(h,w)
        if not active[w]:continue
        d=before[w]
        d['packets']+=1
        d['polynomial']+=len(q)
        d['exterior'][j]+=len(e)
        r=q.copy()
        while r:
            p=min(r)
            c=r[p]
            if p not in data[w]:
                ci=pow(c,-1,P)
                data[w][p]={a:t*ci%P for a,t in r.items()}
                charge(0,len(r))
            v=data[w][p]
            assert v[p]==1
            charge(0,len(v))
            for a,t in v.items():Q.B.push(r,a,-c*t)
            u=ext[j,w,p]
            charge(1,len(e))
            for a,t in e.items():Q.B.push(u,a,c*t)
    groups=[]
    hashed=[]
    for w,bb in sorted(data.items()):
        a=before[w]
        E=[0]*nrows
        overlap=0
        d=0
        for p,q in sorted(bb.items()):
            e=[ext[j,w,p] for j in range(nrows)]
            if not any(e):continue
            d+=1
            for j in range(nrows):E[j]+=len(e[j])
            overlap+=len(e[0].keys()&e[1].keys()) if nrows==2 else 0
            hashed.append((w,sorted(q.items()),[sorted(v.items()) for v in e]))
        groups.append(dict(weight=int(w),multiplicity=active[w],raw_packets=a['packets'],right_rank=len(bb),
                           live_right_rank=d,original_exterior=a['exterior'],compressed_exterior=E,
                           compressed_shared_exterior_keys=overlap))
    ext0=[sum(a['original_exterior'][j]*a['multiplicity'] for a in groups) for j in range(nrows)]
    ext1=[sum(a['compressed_exterior'][j]*a['multiplicity'] for a in groups) for j in range(nrows)]
    out=dict(weight_groups=groups,packet_count_before=sum(r['raw_packets'] for r in groups),
                shared_packets_after=sum(r['live_right_rank'] for r in groups),
                multiplicity_weighted_entries_before=ext0,multiplicity_weighted_entries_after=ext1,
                arithmetic_work=mv,compressed_packet_digest=fingerprint(hashed))
    return (out,hashed) if emit else out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    t=monotonic()
    s,sa=old()
    W=np.asarray(s['reduced_functionals'],dtype=np.int64)[[1,3]]
    use=np.flatnonzero(np.any(W,axis=0))
    ww,_=inputs()
    d=Dual([ww[42+j] for j in use],W[:,use],lambda _:None,check_left=False)
    f,_,_,meta=d.reader.high(*PIVOT[:2])
    pp,total=d.packet_data(PIVOT[0],PIVOT[-1],f)
    out=dict(schema='p05-d9-shared-q-cross-preflight-v1',id=PIVOT,rows=[73,75],prime=P,
             highest_normalization=meta,weight_support_digest=fingerprint(W.tolist()),
             literal_support=(use+42).tolist(),no_cross_values=True,
             no_descent_or_cap_retry=True,raw_packets=total,folded_packets=len(pp),
             cost_words='weighted exterior insertion entries, not total solver moves')
    try:
        out.update(compress(pp,tuple(map(int,PIVOT[1]))))
    except RuntimeError as exc:
        out['preflight_blocker']=repr(exc)
    out.update(seconds=monotonic()-t,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
