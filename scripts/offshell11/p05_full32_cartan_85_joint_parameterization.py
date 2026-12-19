#!/usr/bin/env python3
"""Exact dimensions for the solved one-gauge homogeneous kernel chart."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import monotonic
import json

import p05_full32_cartan_85_joint_poles as J
C,J0,M,cl,chars,EV=J.C,J.S,J.M,J.cl,J.chars,J.EV

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    P=J.P
    p=(P/'p05_full32_cartan_85_joint_poles-20261204.json').read_bytes()
    q=(P/'p05_full32_cartan_85_joint_order_zero-20261204.json').read_bytes()
    pole=json.loads(p)
    reg=json.loads(q)
    assert pole['pole_rank']==6 and reg['rank']==4 and reg['relative_survives']==[1,-1]
    f=M.Coefficients()
    blocks={}
    # Literal compact weights on ker and image of the pinned contraction.
    # Act on all redundant coefficient columns, but no theta expansion.
    for ab in f.pairs:
        for j in range(32):
            t0=(*ab,j)
            k=next(iter(f.columns[t0]))
            r=sum(i<16 for i in k)
            wt=chars.enc(cl.sum_weight(k))
            w=f.project({t0:F(1)})
            u=f.contract(w,1)
            if u:
                blocks.setdefault((r,wt),M.Echelon()).insert(u,t0)
            # Verify the coefficient graph on an exact projected kernel
            # basis below, rather than assuming polynomial splitting.
    img=[Counter() for _ in range(4)]
    for (r,w),e in blocks.items():
        img[r][w]=len(e.rows)
    assert list(map(lambda x:sum(x.values()),img))==[0,16,144,128]
    basis=[]
    proj={}
    for ab in f.pairs:
        for j in range(32):
            k=(*ab,j)
            x=f.project({k:F(1)})
            r=sum(v<16 for v in next(iter(f.columns[k])))
            dep=proj.setdefault(r,M.Echelon()).insert(f.contract(x,1),k)
            if dep is None:
                continue
            z={}
            for key,c in dep.items():
                M.accum(z,c,f.project({key:F(1)}))
            if not z:
                continue
            assert not f.contract(z,1)
            h=C.section(f,z)
            assert f.contract(h,1)==f.contract(z,6,F(-1)) and not f.contract(h,6,F(-1))
            if h:
                assert all(sum(i<16 for i in v)==r+2 for v in f.polynomial(h))
            basis.append((r,z))
    raw=[M.Echelon() for _ in range(4)]
    for j,(r,z) in enumerate(basis):
        raw[r].insert(z,j)
    coef_dim=[len(x.rows) for x in raw]
    assert coef_dim==[128,560,432,0]

    active,ext=Counter(),Counter()
    for u in range(256):
        w=chars.enc(tuple(-x for x in J.L.weights[u]))
        active[w]+=(-1)**u.bit_count()
    for s in product((0,1),repeat=8):
        m=tuple(i if h==0 else 15-i for i,h in enumerate(s))
        raw_word=sum(1<<i for i in m)
        v,c=EV.signed_complement(raw_word)
        assert v==raw_word
        ext[chars.enc(cl.sum_weight(m))]+=c
    tr=chars.tensor(active,ext)
    specs=[]
    nfree=0
    for r in range(4):
        for n in range(5,20,2):
            partner=16+2*r-n
            if n>partner or not 0<=n-r<=16:
                continue
            spin=chars.tensor(chars.spin,chars.power(chars.U,min(n-r,16-n+r),True))
            dim=J.icoeff(n,r,spin)-chars.sing(img[r],spin)
            if not dim:
                continue
            assert dim>0
            if partner==n:
                sign=J.icoeff(n,r,tr)-chars.sing(img[r],tr)
                assert (dim+sign)%2==0 and abs(sign)<=dim
                free=(dim+sign)//2
            else:
                sign=None
                free=dim
            specs.append(dict(radical_lambda_degree=r,count=n,reflected_count=partner,
                              scalar_multiplicity=dim,trace_on_self=sign,plus_free=free))
            nfree+=free
    # The target row is a single bound check, not the full augmentation.
    saved=json.loads((P/'p05_full32_cartan_85_one_row_genuine-20261204.json').read_bytes())
    z=F(saved['unscaled_read'])
    c=F(saved['correcting_coefficient'])
    assert z*c==F(-1184159243713904640) and saved['row_not_separator_even_on_genuine_F']
    ans=dict(schema='p05-85-one-gauge-solved-homogeneous-domain-v1',
             exact_negative_pole_receipt=sha256(p).hexdigest(),
             order_zero_rank_control=sha256(q).hexdigest(),
             regular_kernel_coefficient_bidegrees=coef_dim,
             coefficient_graph_checked_nonzero_generators=len(basis),
             exact_compact_regular_even_domain=nfree,exceptional_negative_parameter_dimension=2,
             total_parameter_coordinates_before_output_dependencies=nfree+2,
             literal_regular_blocks=specs,
             actual_target_first_row=str(z*c),actual_AD_first_row_on_regular_column=str(z),
             named_row_coefficient=str(c),full_AD_equals_Ay_not_decided=True,
             missing_literal_map='AD on these explicit regular block bases and the two pole-tail columns, against full Ay',
             runtime_seconds=monotonic()-t)
    a.out.write_text(json.dumps(ans,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    main()
