#!/usr/bin/env python3
"""Source-independent active Koszul pair widths and archived target-bound checks."""
from collections import Counter
from itertools import combinations
import gzip
import hashlib
import json

import numpy as np

import p05_full32_metric_d9_momentum_orbit_cartan as C
import p05_full32_metric_top_chart as T
import p05_full32_nonminimal_metric_filtration_characters as H

O,A,W=C.O,C.A,C.W
D=O.D
FIT='8633f9045530f9aad45dccc4d82647512a3b30c55e2a16ddf7df10e1cc97469b'
TOP='6c8ff3d1e5bef3e3225a8086de07fb87ad3dabc65b4b250bfa1470c8a2c828cc'


def dims():
    s=H.spin(4);spin=Counter(s);u=Counter({(0,)*4:1})
    rr=[u,spin]
    rr += [H.subtract(H.symmetric(s,j),H.symmetric(s,j-2) if j>2 else u) for j in range(2,5)]
    ext={0:u,1:spin,2:H.exterior2_character(s)}
    rad=H.exterior(s,6)
    def m(j,p,v):
        f=H.tensor(rr[j],ext[p])
        if v:f=H.tensor(f,spin)
        return H.mult(H.mul(rad,f,j+p+v),(0,)*4)
    first={(j,p):m(j,p,1) for j,p in ((3,2),(2,1),(3,0),(1,0))}
    null=first[2,1]-first[3,0]-first[1,0]
    # For T=0, D/(lambda.v) is realized by the no-spectator panel
    # with one lower lambda degree. Its d_m image is the next seven.
    low={(j,p):m(j,p,0) for j,p in ((2,2),(3,1),(4,0),(1,1),(2,0),(0,0))}
    closed=low[2,2]-low[3,1]+low[4,0]
    joint=low[1,1]-low[2,0]-low[0,0]
    low_rank=closed-joint
    full=first[3,2]-null
    fixed=full-low_rank
    assert (first[3,2],null,full,low_rank,fixed)==(128,17,111,7,104)
    return dict(compact_domain=128,global_pair_kernel=null,all_spectators_pair_rank=full,
                fixed_spectator_additional_invisible=low_rank,fixed_spectator_pair_rank=fixed,
                top_rank=42,fixed_spectator_top_kernel_row_rank=fixed-42,
                compact_dimensions={f'{j},{p}':d for (j,p),d in first.items()},
                no_spectator_dimensions={f'{j},{p}':d for (j,p),d in low.items()})


def strip_coverage(C0):
    data=gzip.decompress((D/'p05_full32_metric_c10_stripped_support-20261203-stabilizer.txt.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==A.GROUP_SHA
    ups=set()
    cp=np.argmax(abs(C0),axis=0)
    rows=data.decode().splitlines()[2:]
    for line in rows:
        c=list(map(int,line.split()))
        p=[0]*16+[16+c[j] for j in range(0,32,2)]
        assert set(p[i] for i in (16,18))=={16,18}
        for j in range(16,32):
            p[cp[j]]=int(cp[p[j]])
        ups.add(tuple(p[:16]))
    assert len(rows)==5376 and len(ups)==336
    words=set(combinations(range(16),5))
    counts=[]
    while words:
        first=min(words)
        orbit={tuple(sorted(p[j] for j in first)) for p in ups}
        assert any(5 not in w for w in orbit) and orbit<=words
        counts.append(len(orbit));words-=orbit
    assert len(counts)==40 and sum(counts)==4368
    p=D/'p05_full32_metric_d9_hook_stream_complete-20261203.json'
    assert W.digest(p)==FIT
    r=A.load(p)
    assert r['matched_orbits']==744 and r['untested_orbits']==r['untested_literal_rows']==0
    assert len(r['previous_covered_indices'])==47
    assert 961548+131544==1093092
    return dict(a_line_signed_operators=len(rows),radical_five_orbits=len(counts),
                every_orbit_has_a_five_free_representative=True,stream_certificate=FIT)


def orbit(G,C0):
    A0=np.eye(16,dtype=np.int64)
    assert np.array_equal((C0@(G[0]-G[1]))[16:,16:],2*A0)
    assert np.array_equal(C0@(G[0]-G[1]),np.diag([0]*16+[2]*16))
    assert not np.any(C0[16:,16:])
    for i,g in enumerate(G):
        K=(C0@g)[16:,16:]
        assert np.array_equal(K,(1 if i==0 else -1 if i==1 else 0)*A0)
    a=A0[:,0]+T.I*A0[:,2]
    pairs=list(combinations(range(2,11),2))
    tangent=[(G[i]@G[j])[16:,16:]@a%T.P for i,j in pairs]
    t=T.minor(np.array(tangent).T)
    assert t[0]==15 and t[3]==128
    path=D/'p05_full32_metric_d9_momentum_d2_stabilizer-20261203.json'
    assert W.digest(path)==O.D2_SHA
    S=[]
    for row in A.load(path)['roots']:
        r=np.zeros((16,16),dtype=np.int64);s=r.copy()
        for i,j,x,y in row['compact_terms']:
            m=(G[i]@G[j])[16:,16:]
            r+=x*m;s+=y*m
        assert np.array_equal(r.T,-r) and np.array_equal(s.T,-s)
        assert np.array_equal(r[:,0]-s[:,2],np.zeros(16,dtype=np.int64))
        assert np.array_equal(s[:,0]+r[:,2],np.zeros(16,dtype=np.int64))
        S.append((r+T.I*s)%T.P)
    V=[A0[:,4]];paths=[[]]
    for k,b in enumerate(V):
        for j,l in enumerate(S):
            x=l@b%T.P
            if T.minor([*V,x])[0]>len(V):
                V.append(x);paths.append(paths[k]+[j])
    d=T.minor(V)
    assert d[0]==15 and d[3]==36850 and all(a@b%T.P==0 for b in V)
    return dict(active_quadric_and_momentum_checked=True,complex_open_orbit_rank=t[0],open_orbit_unit=t[3],
                spectator_cyclic_rank=d[0],spectator_cyclic_unit=d[3],spectator_witness_words=paths)


def main():
    g,c=A.literal_clifford()
    top=D/'p05_full32_metric_top_chart-20261203.json'
    assert W.digest(top)==TOP and A.load(top)['characteristic_zero_dimension']==42
    print(json.dumps(dict(schema='p05-d9-compact-pair-normal-form-v1',**dims(),**orbit(g,c),
                         strip_coverage=strip_coverage(c),no_target_refit=True),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
