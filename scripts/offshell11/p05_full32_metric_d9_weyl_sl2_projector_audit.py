#!/usr/bin/env python3
"""Check the reported nonzero coefficient by a transposed single-site string."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from math import factorial
from pathlib import Path
import gzip
import json
import numpy as np

from p05_full32_metric_d9_weyl_sl2_projector import A,DOC,P,Q,PILOT,SEED,sha,WeylFrame,Relations,Budget,digits,push


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    receipt=p.parse_args().receipt
    z=A.load(receipt)
    assert not z.get('blocker') and z['raw_parent']==PILOT and z['raw_seed']==SEED
    assert z['raw_packets']==61 and not z['used_folded_representative']
    assert z['charged']<Q.CAP and z['killed_by_both_selected_root_actions']
    w=z['nonzero_coefficient']
    m=w['exterior_mask'];p0=w['right_key'];j=p0[-1]
    q=tuple(p0[:4])
    i=z['chevalley']['root_index'];r=Q.ROOTS[i]
    f=WeylFrame();T=Relations(f)
    cc=Budget(0)
    assert z['chevalley']['E_scale']==1 and z['chevalley']['F_scale']==1 and i==1
    assert np.array_equal((f.F.roots[r]@f.F.roots[-r]-f.F.roots[-r]@f.F.roots[r])%P,
                          np.diag([digits(k,i) for k in Q.WW])%P)
    a0=DOC/'p05_full32_metric_d9_genuine_global_weyl_dual-20261204-seed.json.gz'
    assert sha(a0)==SEED
    raw={}
    for (m0,k),v in json.loads(gzip.decompress(a0.read_bytes())):
        if k[-1]==j:raw[m0,tuple(k[:4])]=v
    assert len(raw)==9508
    @lru_cache(maxsize=16000)
    def tr_spin(v,root):
        b=v[:3];s=v[3]
        count=Counter(b)
        z={}
        for u,m in count.items():
            j=b.index(u)
            for w,c in T.sp[root][u]:
                k=(*sorted((*b[:j],w,*b[j+1:])),s)
                push(z,k,c*(m if w==u else count.get(w,0)+1))
        for w,c in T.sp[root][s]:push(z,(*b,w),c)
        return z
    def tr(v,root):
        t={}
        for (m,q),c in v.items():
            d=tr_spin(q,root)
            e=Q.B.B.ext_act(m,T.er[root])
            cc.meter('selected_single_site_transpose_entries',len(d)+len(e))
            for a,b in d.items():push(t,(m,a),c*b)
            for a,b in e.items():push(t,(a,q),-c*b)
        return t
    start={(m,q):1}
    out=[]
    for k in range(9):
        v=start
        for _ in range(k):v=tr(v,r)
        cc.meter('literal_seed_pairing_entries',len(v))
        u=sum(c*raw.get(t,0) for t,c in v.items())%P
        d=pow(factorial(k)*factorial(k+1)%P,-1,P)
        out.append(dict(k=k,transposed_site_support=len(v),order_pairing=u,coefficient=(-1)**k*u*d%P))
        start=tr(start,-r)
    full=sum(a['coefficient'] for a in out)%P
    assert full==w['full_coefficient']==46523
    assert all(a['coefficient']==0 for a in out[6:])
    print(json.dumps(dict(schema='p05-diagonal-sl2-single-site-audit-v1',receipt=sha(receipt),
                          prime=P,root_index=i,exterior_mask=m,right_key=p0,raw_seed=SEED,
                          contributions=out,exact_projected_coefficient=full,
                          metered_transpose_entries=cc.used,no_full_projection_replay=True,
                          no_full_Lorentz_invariant_witness=True),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
