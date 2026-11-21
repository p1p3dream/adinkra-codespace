#!/usr/bin/env python3
"""Write paired short-Weyl and literal lowering plans for the modular B5 frame."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path

from stage_frozen_Maxwell_B5_frame import sha


P=257


def residue(c):
    c=Q(c)
    return c.numerator*pow(c.denominator,-1,P)%P


def inverse_tables(D,exact=False):
    spin=D['old_to_short_spin']
    vec=D['old_to_short_vector']
    assert D['table_encoding']=='destination, sign, power of two'
    s=[None]*32
    h=[None]*320
    entry=lambda j,r,k:(j,r,k) if exact else (j,residue(r*Q(2)**k))
    for j,(a,r,k) in enumerate(spin):
        s[a]=entry(j,r,-k)
        for v,(b,t,l) in enumerate(vec[1:],start=1):
            h[32*(b-1)+a]=entry(32*(v-1)+j,r*t,-k-l)
    assert all(x is not None for x in s+h)
    return s,h


def exact_scales(f):
    with f.open() as h:
        hdr=h.readline().split()
        assert hdr[0] in ('FK_AST_B5_Q1','FK_AST_B5_Q2')
        n=int(hdr[1])
        ret=[]
        for _ in range(n):
            k,s,t,e,b=map(int,h.readline().split())
            ret.append(b)
            for z in range(4):
                for _ in range(int(h.readline())): h.readline()
    return ret


def stage(short, long, frame):
    S=json.loads(short.read_text())
    L=json.loads(long.read_text()) if long else None
    if L is not None:
        assert S['anchor_weight']==L['target_weight']
        assert S['input_sha256']==L['input_sha256']
    p=S['simple_lowering_scale_for_B5']
    for n,z in enumerate(S['types']):
        d=frame/f'H{n}'
        prior=d/'device-selection.json'
        selection=json.loads(prior.read_text())
        assert z['type_weight']==selection['weight']
        if L is not None:
            assert z['type_weight']==L['types'][n]['type_weight']
        hashes={}
        for name,A in (('short',S),('long',L)):
            if A is None:
                continue
            s,h=(inverse_tables(S['receiver_weyl_rotor']) if name=='short' else
                 ([(j,1) for j in range(32)],[(j,1) for j in range(320)]))
            rows=[]
            raw=defaultdict(Q)
            for j,w,r,t in A['exact_donor_terms']:
                if j!=n:continue
                c=Q(r,t)
                indices=[]
                for a in w:
                    j,b,e=p[a]
                    c*=Q(b,e)
                    indices.append(j)
                raw[tuple(indices)]+=c
            for w,c in sorted(raw.items()):
                q=residue(c)
                if q:rows.append((q,len(w),*w))
            assert rows
            f=d/f'{name}.transport.plan'
            f.write_text(f'FK_B5_TRANSFER_1 {P} {len(rows)}\n'+''.join(
                ' '.join(map(str,r))+'\n' for r in rows+s+h))
            hashes[name]=dict(plan=f.name,sha256=sha(f),words=len(rows),
                              max_depth=max(r[1] for r in rows),lowering_steps=sum(r[1] for r in rows))
        es=exact_scales(d/selection['selected'][0]['rational'])
        raw=defaultdict(Q)
        for j,w,r,t in S['exact_donor_terms']:
            if j!=n:continue
            c=Q(r,t); ids=[]
            for a in w:
                j,b,e=p[a]
                c*=Q(b,e*es[j]);ids.append(j)
            raw[tuple(ids)]+=c
        dd=lcm(*(v.denominator for v in raw.values()))
        exact=[(int(v*dd),len(w),*w) for w,v in sorted(raw.items()) if v]
        e=d/'short.exact-transport.plan'
        u,v=inverse_tables(S['receiver_weyl_rotor'],exact=True)
        e.write_text(f'FK_B5_TRANSPORT_Q1 {len(exact)} {dd}\n'+''.join(
            ' '.join(map(str,r))+'\n' for r in exact+u+v))
        (d/'transfer-plan.json').write_text(json.dumps(dict(
            schema='11d-frozen-Maxwell-short-Weyl-transfer-v1',prime=P,
            short_exact_donor_sha256=sha(short),long_exact_donor_sha256=sha(long) if long else None,
            projector_selection_sha256=sha(prior),plans=hashes,
            exact_short_plan=e.name,exact_short_sha256=sha(e)),indent=2)+'\n')
        print(d.name,hashes,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('short',type=Path)
    p.add_argument('long',type=Path,help='Use - for short route only')
    p.add_argument('frame',type=Path)
    a=p.parse_args()
    stage(a.short,None if a.long==Path('-') else a.long,a.frame)
