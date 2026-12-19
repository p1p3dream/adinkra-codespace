#!/usr/bin/env python3
"""Bound the literal AD augmentation after exact one-gauge parameterization."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path
import json

import p05_full32_cartan_85_joint_poles as J

P=J.P
L,cl,B,chars=J.L,J.cl,J.B,J.chars
CAP=15_000_000

def rowdim(j,n,r,z=None):
    if not 0<=n-r<=16:
        return 0
    t=z if z is not None else chars.tensor(chars.spin,chars.power(chars.U,min(n-r,16-n+r),True))
    d=min(r,j-r)
    return chars.sing(chars.grav(j,r),t)-sum((-1)**i*chars.mult(chars.tensor(t,chars.symV(d-i)),
                      tuple(j+2*(q<i) for q in range(4))) for i in range(d+1))

def target_trace():
    active,ext=Counter(),Counter()
    for u in range(256):
        active[chars.enc(tuple(-a for a in L.weights[u]))]+=(-1)**u.bit_count()
    for q in product((0,1),repeat=8):
        m=tuple(i if e==0 else 15-i for i,e in enumerate(q))
        n=sum(1<<i for i in m)
        g,c=J.EV.signed_complement(n)
        assert g==n
        ext[chars.enc(cl.sum_weight(m))]+=c
    return chars.tensor(active,ext)

def source_overhead(n,r):
    a=3-r
    m=16-n+r
    W={cl.sum_weight(x+y) for x in combinations_with_replacement((24,31),a)
                         for y in combinations_with_replacement((0,7),r)}
    ex=cl.radical_masks(m)
    basis=sorted({(u,a) for u in range(256) if u.bit_count()%2==(3-m)%2 for g in W
                  for a in ex.get(tuple(x+y for x,y in zip(g,L.weights[u])),())})
    moves=0
    for rr,ss,sa,sr in L.acts:
        ext={a:B.exterior(a,rr) for u,a in basis}
        moves+=sum(len(ss[u])+len(ext[a])+bool((3-r)*sa+r*sr) for u,a in basis)
    return len(basis),moves

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    p=(P/'p05_full32_cartan_85_joint_parameterization-20261204.json').read_bytes()
    j=json.loads(p)
    assert j['total_parameter_coordinates_before_output_dependencies']==125
    tr=target_trace()
    rows=[]
    for r in range(5):
        for n in range(3,20,2):
            m=16+2*r-n
            if n>m:
                continue
            k=rowdim(4,n,r)
            if not k:
                continue
            assert k==rowdim(4,m,r)
            t=rowdim(4,n,r,tr) if n==m else None
            if t is not None:
                assert abs(t)<=k and (k-t)%2==0
            rows.append(dict(count=n,r=r,partner=m,raw=k,
                      self_trace=t,odd_domain=k if t is None else (k-t)//2))
    nr=sum(v['odd_domain'] for v in rows)
    assert sum(rowdim(4,n,r) for n in range(3,20,2) for r in range(5))==1198
    prices=[]
    for b in j['literal_regular_blocks']:
        n,r=b['count'],b['radical_lambda_degree']
        k,w=source_overhead(n,r)
        prices.append(dict(count=n,r=r,scalar_columns=b['plus_free'],
                           ambient_weight_coordinates=k,
                           stabilizer_transition_upper_before_relation_or_orbit_reduction=w))
    out=dict(schema='p05-85-AD-remaining-augmentation-price-v1',
             parameter_receipt=sha256(p).hexdigest(),
             actual_named_row_augmented=[j['actual_AD_first_row_on_regular_column'],j['actual_target_first_row']],
             named_row_only_rank_vs_augmented=[1,1],full_gate_not_decided=True,
             homogeneous_odd_target_maximum_coordinates=nr,literal_free_input_coordinates=125,
             complete_grade_five_AD_matrix_before_target_relations=[nr,125],
             output_blocks=rows,source_preflight=prices,
             summed_raw_stabilizer_transition_upper=sum(b['stabilizer_transition_upper_before_relation_or_orbit_reduction'] for b in prices),
             budget=CAP,remaining_map='evaluate actual AD cochains on the regular kernel-even bases plus both exact pole-tail generators; append the complete Ay row vector')
    a.out.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
