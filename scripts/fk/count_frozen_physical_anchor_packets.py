#!/usr/bin/env python3
"""Exact all-grade counts for the six finite physical lift packets."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import comb, prod
from pathlib import Path

from count_frozen_Maxwell_top_packet import RHO,SPIN,VECTOR,ZERO,exterior,plus,tensor


def minus(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def parity(q):
    return (-1)**sum(a>b for j,a in enumerate(q) for b in q[j+1:])


def dominant(w):
    return tuple(sorted(map(abs,w),reverse=True))


WEYL=[(tuple(s[j]*RHO[a] for j,a in enumerate(p)),parity(p)*prod(s))
      for p in permutations(range(5)) for s in product((-1,1),repeat=5)]
B4RHO=RHO[1:]
B4WEYL=[(tuple(s[j]*B4RHO[a] for j,a in enumerate(p)),parity(p)*prod(s))
        for p in permutations(range(4)) for s in product((-1,1),repeat=4)]


def orbit_regular(w):
    if 0 in w or len(set(map(abs,w)))<len(w):
        return None
    p=sorted(range(len(w)),key=lambda j:-abs(w[j]))
    return tuple(abs(w[j]) for j in p),parity(p)*(-1)**sum(a<0 for a in w)


def donor(lam_rep,d):
    # Racah-Speiser: act on the Weyl anti-symmetrizer of d*omega_1.
    z=Counter()
    mu=(2*d,0,0,0,0)
    for w,n in lam_rep.items():
        out=orbit_regular(plus(plus(mu,RHO),w))
        if out is not None:
            a,s=out
            z[minus(a,RHO)]+=s*n
    assert min(z.values(),default=0)>=0
    return {a:b for a,b in z.items() if b}


def dimension(w):
    x=plus(w,RHO)
    out=prod(x)*prod(x[i]**2-x[j]**2 for i,j in combinations(range(5),2))
    D=prod(RHO)*prod(RHO[i]**2-RHO[j]**2 for i,j in combinations(range(5),2))
    q,s=divmod(out,D)
    assert not s and q>0
    return q


def weyl_character(lam):
    """Exact B5 character from Freudenthal on dominant doubled weights."""
    roots=[tuple(2 if k==i else 0 for k in range(5)) for i in range(5)]
    roots += [tuple(2 if k==i else s if k==j else 0 for k in range(5))
             for i,j in combinations(range(5),2) for s in (-2,2)]
    dot=lambda x,y:sum(a*b for a,b in zip(x,y,strict=True))
    caps=[sum(lam[:k]) for k in range(1,6)]
    candidates=[w[::-1] for w in combinations_with_replacement(range(lam[0]%2,lam[0]+1,2),5)
                if all(sum(w[-k:])<=caps[k-1] for k in range(1,6))]
    a=plus(lam,RHO); M={lam:1}
    for w in sorted(candidates,key=lambda t:-dot(t,t)):
        if w==lam:continue
        n=0
        for r in roots:
            t=plus(w,r)
            while max(map(abs,t))<=lam[0]:
                n+=2*dot(t,r)*M.get(dominant(t),0)
                t=plus(t,r)
        b=plus(w,RHO)
        c=dot(a,a)-dot(b,b); assert c>0
        q,s=divmod(n,c)
        assert not s and q>=0
        if q:M[w]=q
    out=Counter()
    for w,k in M.items():
        for v in set(permutations(w)):
            for t in set(product(*[(-x,x) if x else (0,) for x in v])):
                out[t]=k
    assert sum(out.values())==dimension(lam)
    assert donor(out,0)=={lam:1}
    return out


def reps():
    V=Counter(VECTOR); S=Counter(SPIN)
    V2=exterior(VECTOR,2)
    A=exterior(VECTOR,4)
    R=tensor(V2,S)-tensor(V,S)
    pairs=[w for w,v in V2.items() for _ in range(v)]
    C=Counter(plus(x,y) for x,y in combinations_with_replacement(pairs,2))
    C-=A
    C-=Counter(plus(x,y) for x,y in combinations_with_replacement(VECTOR,2))
    H=tensor(V,S)-S
    for w,a,n in (((2,2,2,2,0),A,330),((3,3,1,1,1),R,1408),((4,4,0,0,0),C,1144),
                  ((3,1,1,1,1),H,320)):
        assert sum(a.values())==n==dimension(w)
        assert donor(a,0)=={w:1}
    return A,R,C,H


def halfcounts():
    T=[]
    for start in (0,16):
        z=[Counter() for _ in range(17)]
        z[0][ZERO]=1
        for j in range(start,start+16):
            for k in range(j-start+1,0,-1):
                for w,x in z[k-1].items():
                    z[k][plus(w,SPIN[j])]+=x
        assert all(sum(q.values())==comb(16,k) for k,q in enumerate(z))
        T.append(z)
    return T


def monogenic_character(m):
    """Highest harmonic spinor-tensor summand of R_m tensor S."""
    assert m>=0
    levels=[Counter() for _ in range(m+1)]
    levels[0][ZERO]=1
    for v in VECTOR:
        for d in range(1,m+1):
            for w,c in levels[d-1].items():levels[d][plus(w,v)]+=c
    S=Counter(SPIN)
    H=Counter()
    for d in range(m+1):
        harmonic=levels[d]-(levels[d-2] if d>=2 else Counter())
        top=tensor(harmonic,S)
        assert all(top[w]>=c for w,c in H.items())
        H=top-H
        assert sum(H.values())==dimension((2*d+1,1,1,1,1))
    return H


def run(out,flat_gauge=False,flat_spinor=False,flat_spinor_multiple=False,flat_spinor_power=None,
        flat_spinor_threeform=False,flat30_weight=None,flat29_weight=None,flat28_weight=None):
    assert sum((flat_gauge,flat_spinor,flat_spinor_multiple,flat_spinor_power is not None,
                flat_spinor_threeform,flat30_weight is not None,flat29_weight is not None,
                flat28_weight is not None))<=1
    power=int(flat_spinor_multiple) if flat_spinor_power is None else flat_spinor_power
    flat=flat_gauge or flat_spinor or power or flat_spinor_threeform or any(
        w is not None for w in (flat30_weight,flat29_weight,flat28_weight))
    A,R,C,H=reps()
    half=halfcounts()
    def ext(m,w):
        if any(abs(x)>m or (m-x)&1 for x in w):
            return 0
        return ext0(m,dominant(w))
    @lru_cache(None)
    def ext0(m,w):
        a=(m-w[0])//2; b=m-a
        left,right=half[0][a],half[1][b]
        if len(left)>len(right):
            left,right=right,left
        return sum(x*right.get(minus(w,v),0) for v,x in left.items())
    def ch(r,h,w):
        return ch0(min(r,32-r),h,dominant(w))
    @lru_cache(None)
    def ch0(m,h,w):
        if w[0]>m+(3 if h else 0):
            return 0
        if not h:
            return ext(m,w)
        return sum(x*ext(m,minus(w,v)) for v,x in H.items())
    @lru_cache(None)
    def multiplicity(r,h,w):
        wt=plus(w,RHO)
        reads=Counter()
        for x,s in WEYL:
            v=dominant(minus(wt,x))
            if v[0]<=min(r,32-r)+(3 if h else 0):
                reads[v]+=s
        n=sum(s*ch(r,h,x) for x,s in reads.items() if s)
        assert n>=0
        return n
    def b4(r,h,w):
        wt=plus(w[1:],B4RHO)
        q=Counter()
        for x,s in B4WEYL:
            v=dominant((w[0],*minus(wt,x)))
            if v[0]<=min(r,32-r)+(3 if h else 0):
                q[v]+=s
        n=sum(s*ch(r,h,v) for v,s in q.items() if s)
        assert n>=0
        return n
    metadata=[]
    physical=(
        ('Maxwell',A,(2,2,2,2,0),(31,32),(33,34)),
        ('Rarita',R,(3,3,1,1,1),(32,33),(34,35)),
        ('Einstein',C,(4,4,0,0,0),(33,34),(35,36)),
    )
    families=[(n,r,w,(('matter',m),('metric',g))) for n,r,w,m,g in physical]
    if flat_gauge:
        G=exterior(VECTOR,3)
        wt=(2,2,2,0,0)
        assert sum(G.values())==165==dimension(wt) and donor(G,0)=={wt:1}
        families=[('StrictFlatA3Top',G,wt,(('flat-precursor',(33,34)),))]
    if flat_spinor:
        G=Counter(SPIN); wt=(1,1,1,1,1)
        assert sum(G.values())==32==dimension(wt) and donor(G,0)=={wt:1}
        families=[('StrictFlatA3Spin31',G,wt,(('flat-precursor',(32,33)),))]
    if power:
        wt=(2*power+1,1,1,1,1)
        G=monogenic_character(power)
        if power==1:assert G==H
        assert donor(G,0)=={wt:1}
        tag='StrictFlatA3Spin31FirstMultiple' if power==1 else f'StrictFlatA3Spin31Multiple{power}'
        families=[(tag,G,wt,(('flat-precursor',(32+2*power,33+2*power)),))]
    if flat_spinor_threeform:
        wt=(3,3,3,1,1)
        G=tensor(exterior(VECTOR,3),Counter(SPIN))-tensor(exterior(VECTOR,2),Counter(SPIN))
        assert sum(G.values())==3520==dimension(wt) and donor(G,0)=={wt:1}
        families=[('StrictFlatA3Spin31Threeform',G,wt,(('flat-precursor',(32,33)),))]
    if flat30_weight is not None:
        wt=tuple(flat30_weight); G=weyl_character(wt)
        families=[('StrictFlatA3PBW30',G,wt,(('flat-precursor',(31,32)),))]
    if flat29_weight is not None:
        wt=tuple(flat29_weight); G=weyl_character(wt)
        families=[('StrictFlatA3PBW29',G,wt,(('flat-precursor',(30,31)),))]
    if flat28_weight is not None:
        wt=tuple(flat28_weight); G=weyl_character(wt)
        families=[('StrictFlatA3PBW28',G,wt,(('flat-precursor',(29,30)),))]
    for name,rep,wt,packets in families:
        for lane,(wh,ws) in packets:
            blocks=[]
            for h,w in ((True,wh),(False,ws)):
                fields=[]
                for r in reversed(range(w%2,33,2)):
                    d=(w-r)//2
                    if d<0:continue
                    anchor=minus(wt,(2*d,0,0,0,0))
                    n=ch(r,h,anchor)
                    if n:
                        assert r+min(r,32-r)>=w-wt[0]-(3 if h else 0)
                    types=donor(rep,d)
                    if d>=2:
                        dd=comb(10+d,d)-comb(8+d,d-2)
                    else:
                        dd=comb(10+d,d)
                    assert sum(v*dimension(a) for a,v in types.items())==dd*sum(rep.values())
                    mult=[(a,v,multiplicity(r,h,a)) for a,v in sorted(types.items())]
                    c=sum(x*y for _,x,y in mult)
                    # Cyclic-anchor injectivity is independent of character formula.
                    assert c<=n
                    extras={}
                    if not flat:
                        lev=b4(r,h,anchor) if n else 0
                        nxt=(anchor[0]-2,anchor[1]+2,*anchor[2:])
                        target=b4(r,h,nxt) if lev else 0
                        assert c<=lev and lev-c<=target
                        extras=dict(Levi_B4_highest_dimension=lev,
                            F1_target_Levi_B4_highest_dimension=target,exact_F1_rank_on_Levi_highest=lev-c)
                    fields.append(dict(exterior_degree=r,momentum_degree=d,anchor_weight=list(anchor),
                        open_pair_coordinates=n,hom_dimension=c,
                        types=[dict(weight=a,donor=v,receiver=t) for a,v,t in mult],**extras))
                    print(name,lane,'H' if h else 'scale',r,d,n,c,flush=True)
                blocks.append(dict(field='frame' if h else 'scale',weight=w,
                      largest_eligible_momentum_degree=max((q['momentum_degree'] for q in fields if q['hom_dimension']),default=None),
                      total_intertwiners=sum(q['hom_dimension'] for q in fields),grades=fields))
            metadata.append(dict(sector=name,packet=lane,doubled_generator_highest_weight=wt,
                                 carriers=blocks,total_intertwiners=sum(x['total_intertwiners'] for x in blocks)))
    M=metadata[0]
    if not flat:
        for d,want in enumerate((1,17,53,105)):
            actual=sum(q['hom_dimension'] for x in M['carriers'] for q in x['grades'] if q['momentum_degree']==d)
            assert actual==want,(d,actual)
        extras=dict(checked_partial_Maxwell_dimensions=[1,17,53,105])
    elif flat_gauge:
        assert all(x['largest_eligible_momentum_degree']<=9 for x in M['carriers'])
        extras=dict(scope='Complete finite covariant inventory for lifting the pure top-volume strict flat three-form generator with zero Riemann. No source operator rank is claimed.')
    elif flat_spinor:
        extras=dict(scope='Complete finite candidate source inventory for the degree-two pure PBW-grade-31 flat three-form spinor generator. No lift is claimed.')
    elif power:
        extras=dict(scope='Complete finite candidate inventory for homogeneous momentum multiples of the degree-two spinor generator.',
                    spinor_momentum_power=power,spinor_donor_dimension=dimension((2*power+1,1,1,1,1)))
    elif flat_spinor_threeform:
        extras=dict(scope='Complete finite candidate inventory for the quadratic PBW31 gamma-traceless three-form-spinor target.',
                    spinor_donor_dimension=3520)
    elif flat29_weight is not None:
        extras=dict(scope='Complete finite candidate inventory for one quadratic pure PBW29 target irrep.',
                    donor_dimension=dimension(tuple(flat29_weight)))
    elif flat28_weight is not None:
        extras=dict(scope='Complete finite candidate inventory for one quadratic pure PBW28 target irrep.',
                    donor_dimension=dimension(tuple(flat28_weight)))
    else:
        extras=dict(scope='Complete finite candidate inventory for one quadratic pure PBW30 target irrep.',
                    donor_dimension=dimension(tuple(flat30_weight)))
    out.write_text(json.dumps(dict(schema=('11d-frozen-strict-flat-top-covariant-packet-v1'
        if flat_gauge else '11d-frozen-strict-flat-spinor31-covariant-packet-v1'
        if flat_spinor else '11d-frozen-strict-flat-spinor31-first-momentum-covariant-packet-v1'
        if power else '11d-frozen-strict-flat-spinor31-threeform-covariant-packet-v1'
        if flat_spinor_threeform else '11d-frozen-strict-flat-pbw30-covariant-packet-v1'
        if flat30_weight is not None else '11d-frozen-strict-flat-pbw29-covariant-packet-v1'
        if flat29_weight is not None else '11d-frozen-strict-flat-pbw28-covariant-packet-v1'
        if flat28_weight is not None else '11d-frozen-six-finite-covariant-packets-v1'),
        counting='Racah-Speiser on the harmonic momentum donor; Weyl alternant on the two-half exterior Cauchy weight table',
        packets=metadata,**extras),
        indent=2,sort_keys=True)+'\n')
    print([(h['sector'],h['packet'],h['total_intertwiners']) for h in metadata],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    g=p.add_mutually_exclusive_group()
    g.add_argument('--flat-gauge',action='store_true')
    g.add_argument('--flat-spinor',action='store_true')
    g.add_argument('--flat-spinor-multiple',action='store_true')
    g.add_argument('--flat-spinor-power',type=int,choices=range(1,18))
    g.add_argument('--flat-spinor-threeform',action='store_true')
    g.add_argument('--flat30-weight',type=int,nargs=5)
    g.add_argument('--flat29-weight',type=int,nargs=5)
    g.add_argument('--flat28-weight',type=int,nargs=5)
    a=p.parse_args()
    run(**vars(a))
