#!/usr/bin/env python3
"""Exact signed right-volume valuation on the pinned theta lattice."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
from math import prod

import p05_full32_cartan_regular_lorentz_operator_gate as A

H=A.h
ALL=(1<<16)-1
ORDER=tuple(i for j in range(8) for i in (j,15-j))

def hfile(p,s):
    b=p.read_bytes()
    assert sha256(b).hexdigest()==s
    return b

def reorder(xs):
    return (-1)**sum(a>b for i,a in enumerate(xs) for b in xs[i+1:])

def word(m):
    return tuple(i for i in range(16) if (m>>i)&1)

def put(z,k,v):
    a=z.get(k,0)+v
    if a:
        z[k]=a
    else:
        z.pop(k,None)

def radical(i,m):
    # P_a from archived rad(a): remove the active parity for the radical
    # volume, which uses it sixteen times and commutes with it.
    if not (m>>i)&1:
        yield m^(1<<i),0,(-1)**(m&((1<<i)-1)).bit_count()
    j=15-i
    if (m>>j)&1:
        yield m^(1<<j),1,-H[i]*(-1)**(m&((1<<j)-1)).bit_count()

def pair(i,m):
    j=15-i
    d={(m,1):H[i]}
    for a,r,x in radical(j,m):
        for b,s,y in radical(i,a):
            put(d,(b,r+s),x*y)
    (out,power),sign=next(iter(d.items()))
    assert len(d)==1 and sign in (1,-1)
    return out,power,sign

def active_pair(i,v):
    z={v:H[i]}
    for a,c in A.cl.pc.g(15-i,v).items():
        for b,d in A.cl.pc.g(i,a).items():
            put(z,b,c*d)
    assert z=={v:(H[i] if v>>i&1 else -H[i])}
    return z[v]

def signed_complement(m):
    mp=int(f'{ALL^m:016b}'[::-1],2)
    s=reorder([j for j in ORDER if (m>>j)&1])
    s*=reorder([j for j in ORDER if (mp>>j)&1])
    for i in range(8):
        a,b=(m>>i)&1,(m>>(15-i))&1
        if a!=b:
            s*=(-1 if a else 1)*H[i]
    return mp,s

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    P=A.A.L.P05 if hasattr(A.A,'L') else A.N.L.P05
    old=hfile(P/'p05_full32_cartan_regular_lorentz_operator_gate-20261203.json',
              'd34a5b4e599519ac77aa8c4c205fb76cd431f76d2679fffec36270fe18b790f6')
    assert json.loads(old)['physical_parameter_transport']=='t_phys=-2 delta_red'
    sa=hfile(P/'p05_full32_cartan_saturated_equation_target-20261203.json',
             '1af3b6dad2894f5cada46273f17402165be1e55571d591a52c4d1401b58c63e5')
    v=hfile(P/'p05_full32_cartan_pinned_wave_membership_audit-20261204.json',
             'c239d3dafbcd54571073d8b4c449fe1457f32d1493b84e954644f0aba3a0ddc2')
    assert json.loads(v)['no_pole_coefficients_used']
    assert reorder(ORDER)==prod(H[i] for i in range(8))==1
    for u in range(256):
        assert prod(active_pair(i,u) for i in range(8))==(-1)**u.bit_count()

    checks=0
    for i in range(16):
        for m in {0,ALL,1<<i,1<<(15-i), (1<<i)|(1<<(15-i)), 0x5555, 0xaaaa}:
            for u in (0,1,3,255):
                actual=A.right(i)({(0,-1,u,word(m)):F(1)})
                expected={(r,-1,u,word(x)):F(s*(-1)**u.bit_count()) for x,r,s in radical(i,m)}
                assert actual==expected
                checks+=1

    c=Counter()
    hh=sha256()
    for m in range(1<<16):
        t=m
        exp=0
        sign=1
        for i in reversed(range(8)):
            t,r,s=pair(i,t)
            exp+=r
            sign*=s
        tt,ss=signed_complement(m)
        assert (t,exp,sign)==(tt,m.bit_count(),ss)
        assert signed_complement(tt)==(m,ss)
        r=16-m.bit_count()
        assert tt.bit_count()==r
        c[r,exp-8,sign]+=1
        hh.update(t.to_bytes(2,'little')+bytes((exp,int(sign>0))))
    d=dict(schema='p05-cartan-pinned-signed-theta-volume-v1',
           actual_right_lorentz_receipt=sha256(old).hexdigest(),
           wave_membership_audit=sha256(v).hexdigest(),
           saturated_equation_target=sha256(sa).hexdigest(),
           antisymmetrized_order='radical ascending, active ascending',
           pair_order=ORDER,pair_reordering_sign=1,
           hyperbolic_metric_signs=[H[i] for i in range(16)],
           checked_actual_radical_slot_controls=checks,checked_active_masks=256,
           checked_literal_radical_volume_masks=65536,radical_volume_hash=hh.hexdigest(),
           actual_radical_theta_degree='16 minus packed radical mask size',
           active_volume_sign='(-1)^popcount(active right Fock mask)',
           square_of_volume='delta^16',normalization='B/delta^8 with q=-4*delta and sqrt(c)=4^-8',
           signed_histogram=[(r,ex,s,n) for (r,ex,s),n in sorted(c.items())],
           lift_theta_degrees=[0,1,2,3],lift_image_valuation_lower_bound=5,
           unchanged_gauge=True,no_metric_contraction=True)
    a.out.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    main()
