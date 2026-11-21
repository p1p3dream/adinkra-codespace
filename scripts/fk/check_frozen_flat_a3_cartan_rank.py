#!/usr/bin/env python3
"""Refine the null radical rank into exact Spin(9) Cartan and Weyl classes."""
import argparse
from collections import Counter, defaultdict
import ctypes as ct
import hashlib
from itertools import combinations, product
import json
from math import comb, factorial, prod
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import PIN, signed_comp
from lift_frozen_flat_a3_radical_rank import verify_lifts

SPATIAL = tuple(range(2,11))
ZERO = (0,)*4
PAIRS = tuple(combinations(range(9),2))
PRIMES = (65537,131071)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))


def monomial_frame(d):
    """Exact over Gaussian integers: only bounded 0, ±1, ±i, ±2, ±2i data."""
    g = {k:tuple((t-16,c) for t,c in d[k][16:]) for k in SPATIAL}
    assert all(0 <= t < 16 and c in (-1,1) for row in g.values() for t,c in row)
    cartan = [signed_comp(g[k],g[k+1]) for k in range(2,10,2)]
    raw_spin = []
    for a in range(16):
        b, x = cartan[0][a]
        if b < a:
            continue
        assert b != a and cartan[0][b] == (a,-x)
        for sgn in (-1,1):
            z = sgn*1j/cartan[0][b][1]
            ww=[]
            for M in cartan:
                assert M[a][0]==b and M[b][0]==a
                c = z*M[b][1]
                assert M[a][1] == c*z and c in (-1j,1j)
                ww.append(int(c.imag))
            raw_spin.append((tuple(ww), ((a,1+0j),(b,z))))
    weights = [q for q,_ in raw_spin]
    assert len(raw_spin)==16 and set(weights)==set(product((-1,1),repeat=4))
    vector = []
    for a in range(4):
        for sgn in (-1,1):
            w=tuple(2*sgn if j==a else 0 for j in range(4))
            vector.append((w, ((2+2*a,1+0j),(3+2*a,sgn*1j))))
    vector.append((ZERO, ((10,1+0j),)))
    raw_image = {}
    for i,(v,Gs) in enumerate(vector):
        for s,(w,X) in enumerate(raw_spin):
            result=[0j]*16
            for k,co in Gs:
                for a,x in X:
                    t,c=g[k][a]
                    result[t]+=x*co*c
            total=add(v,w)
            if total not in weights:
                assert all(x==0 for x in result)
                continue
            t=weights.index(total)
            Y=raw_spin[t][1]
            z=result[Y[0][0]]
            expected=[0j]*16
            for j,c in Y:
                expected[j]=c*z
            assert result == expected
            assert abs(z) in (1,2)
            raw_image[i,s]=t,z
    phase={0:1+0j}
    while len(phase)<16:
        start=len(phase)
        for (_,s),(t,c) in raw_image.items():
            if s in phase and t not in phase:
                phase[t]=phase[s]*c/abs(c)
        assert len(phase)>start
    out={}
    for k,(t,c) in raw_image.items():
        z=c*phase[k[1]]/phase[t]
        assert z.imag==0 and z.real in (-2,-1,1,2)
        out[k]=(t,int(z.real))
    return weights,[w for w,_ in vector],out


def masks_buckets(degree,S):
    result=defaultdict(list)
    weights={}
    for bits in combinations(range(16),degree):
        mask=sum(1<<x for x in bits)
        w=tuple(-sum(S[s][u] for s in bits) for u in range(4))
        result[w].append(mask)
        weights[mask]=w
    return result,weights


def orbit(weight):
    distinct=factorial(4)//prod(factorial(n) for n in Counter(weight).values())
    return distinct * 2**sum(x!=0 for x in weight)


def dominant(w):
    return w[0]>=w[1]>=w[2]>=w[3]>=0


def prepare(d,frame):
    S,V,G=frame
    keys,_=masks_buckets(d,S)
    outkeys,ow=masks_buckets(d+1,S)
    src={p:add(V[p[0]],V[p[1]]) for p in PAIRS}
    rep={add(w,z) for w in keys for z in src.values() if dominant(add(w,z))}
    target={add(w,add(a,b)) for w in outkeys for a in V for b in S if dominant(add(w,add(a,b)))}
    for w in sorted(rep | target):
        row={}
        cs=[]
        for i,v in enumerate(V):
            for t,s in enumerate(S):
                for m in outkeys.get(subtract(w,add(v,s)),()):
                    row[i,t,m]=len(row)
        for (a,b),s in src.items():
            for m in keys.get(subtract(w,s),()):
                cs.append((a,b,m))
        mat=np.zeros((len(row),len(cs)),dtype=np.int8)
        for k,(a,b,m) in enumerate(cs):
            for s in range(16):
                bit=1<<s
                if m&bit:
                    continue
                new=m|bit
                sg=(-1 if (m&(bit-1)).bit_count()%2 else 1)
                for i,j,sg2 in ((b,a,1),(a,b,-1)):
                    if (j,s) not in G:
                        continue
                    t,c=G[j,s]
                    assert add(add(V[i],S[t]),ow[new])==w
                    loc=row[i,t,new],k
                    assert mat[loc]==0
                    mat[loc]=c*sg*sg2
        yield w,orbit(w),mat


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('fixture','flint_wrapper','output'):
        p.add_argument(n,type=Path)
    p.add_argument('degree',nargs='+',type=int)
    p.add_argument('--lifts',action='store_true')
    a=p.parse_args()
    raw=a.fixture.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PIN
    g=json.loads(raw)['gamma_columns']
    frame=monomial_frame(g)
    lib=ct.CDLL(str(a.flint_wrapper))
    rank=lib.frozen_flat_a3_modrank
    rank.argtypes=[ct.c_void_p,ct.c_long,ct.c_long,ct.c_ulong]
    rank.restype=ct.c_long
    ns=lib.frozen_flat_a3_left_nullspace
    ns.argtypes=[ct.c_void_p,ct.c_long,ct.c_long,ct.c_ulong,ct.c_void_p,ct.c_long]
    ns.restype=ct.c_long
    output=[]
    for d in a.degree:
        records=[]
        for w,n,m in prepare(d,frame):
            rows,cols=m.shape
            ranks=[rank(m.ctypes.data,rows,cols,p) if rows and cols else 0 for p in PRIMES]
            assert ranks[0]==ranks[1],(d,w,ranks)
            r=ranks[0]
            rec={"Cartan_weight_doubled":w,"Weyl_orbit":n,
                 "rows":rows,"columns":cols,"nonzero":int(np.count_nonzero(m)),
                 "ranks":ranks,"matrix_sha256":hashlib.sha256(m.tobytes()).hexdigest()}
            if a.lifts and r<min(rows,cols):
                right=cols<rows
                z=np.ascontiguousarray(m.T) if right else m
                for q in (2147483647,2305843009213693951):
                    try:
                        cert=verify_lifts(z,ns,r,q)
                    except ValueError:
                        continue
                    break
                else:
                    raise ValueError(('no Q lift',d,w))
                rec['exact_Q_lift']={"side":"right" if right else "left","prime":q,**cert}
            records.append(rec)
        rows=sum(z['rows']*z['Weyl_orbit'] for z in records)
        cols=sum(z['columns']*z['Weyl_orbit'] for z in records)
        assert rows==144*comb(16,d+1) and cols==36*comb(16,d)
        total=sum(z['ranks'][0]*z['Weyl_orbit'] for z in records)
        exact=all(z['ranks'][0]==min(z['rows'],z['columns']) or 'exact_Q_lift' in z for z in records)
        print(d, 'Weyl blocks',len(records),'rank',total,'of',cols,'exact',exact,flush=True)
        output.append({"exterior_degree":d,"rows":rows,"columns":cols,"rank_lower_bound":total,
                       "rank_exact":exact,"dominant_blocks":records})
        a.output.write_text(json.dumps({"schema":"11d-frozen-null-Spin9-Cartan-wedge-rank-v1",
                                        "fixture_sha256":PIN,"degrees":output},indent=2)+'\n')


if __name__=='__main__':
    main()
