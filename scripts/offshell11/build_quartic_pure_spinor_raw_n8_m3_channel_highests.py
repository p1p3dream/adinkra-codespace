#!/usr/bin/env python3
"""B5 m=3 irrep matching and sparse characteristic-zero highest-space rank seals."""
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from functools import lru_cache
from pathlib import Path
from math import prod

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
sys.path.insert(0,str(ROOT/'scripts/fk'))
import export_momentum_quartic_935_source_action_v1 as vec
import count_frozen_physical_anchor_packets as reps
import count_quartic_pure_spinor_raw_n8 as count
import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gamma

P=65521
P2=65537
VPH=(1,6,2,7,3,8,4,9,5,10,0)
VS=(1,-1,-1,-1,1,-1,-1,-1,1,-1,-1)
LOOKUP={w:i for i,w in enumerate(gamma.W)}


def pair_add(u,v):
    return tuple(a+b for a,b in zip(u,v))


def weight(word,weights):
    return tuple(sum(weights[i][j] for i in word) for j in range(5))


def decomp(ch,cap):
    w=count.signed_rho(5)
    r={}
    for a in combinations_with_replacement(range(1,cap+1,2),5):
        h=a[::-1]
        n=count.mult(w,ch,highest=count.pack(h))
        assert n>=0
        if n:r[h]=n
    assert sum(reps.dimension(h)*n for h,n in r.items())==sum(ch.values())
    return r


def inventory():
    pure,*_=count.split_pure_spinor()
    p3=decomp(pure[3],3)
    ext=decomp(count.exterior(count.spin(5),7)[7],7)
    channels=[]
    for h,n in p3.items():
        assert n==1
        r=reps.donor(reps.weyl_character(h),3)
        assert sum(reps.dimension(k)*m for k,m in r.items())==275*reps.dimension(h)
        for k,t in sorted(r.items()):
            if k in ext:
                assert t==1
                channels.append((h,k,ext[k]))
    assert len(channels)==len({x[1] for x in channels})==10
    assert sum(x[2] for x in channels)==11
    return channels,p3,ext


@lru_cache(None)
def sr(i,r):
    w=list(gamma.W[i]);w[r]+=2
    if r<4:w[r+1]-=2
    return LOOKUP.get(tuple(w),-1)


def add(rows,key,i,v):
    if v:
        line=rows[key]
        q=line.get(i,0)+v
        if q:line[i]=q
        else:line.pop(i,None)


def ff_null(n,rows,prime):
    piv={}
    for raw in sorted(rows.values(),key=len):
        a={j:v%prime for j,v in raw.items() if v%prime}
        while a:
            key=min(a)
            val=a[key]
            if key not in piv:
                div=pow(val,-1,prime)
                piv[key]={j:v*div%prime for j,v in a.items()}
                break
            for j,v in piv[key].items():
                q=(a.get(j,0)-val*v)%prime
                if q:a[j]=q
                else:a.pop(j,None)
    free=[i for i in range(n) if i not in piv]
    out=[]
    for j in free:
        v={j:1}
        for k,a in sorted(piv.items(),reverse=True):
            s=-sum(q*v.get(i,0) for i,q in a.items())%prime
            if s:v[k]=s
        assert all(sum(c*v.get(i,0) for i,c in a.items())%prime==0 for a in rows.values())
        out.append(v)
    return free,out


def solve(n,rows,nul):
    ranks=[]
    for p in (P,P2):
        free,k=ff_null(n,rows,p)
        assert len(free)==nul,(n,len(rows),p,len(free),nul)
        ranks.append((free,k))
    return ranks


def vector_metric2(i,j):
    a,b=VPH[i],VPH[j]
    if gamma.ETA[a]!=b:return 0
    return VS[i]*VS[j]*(2 if a==0 else 1)


def build_input(mu,tbl):
    l=defaultdict(list)
    for w in combinations_with_replacement(range(32),3):
        l[weight(w,gamma.W)].append(w)
    cols=[]
    for w in combinations_with_replacement(range(11),3):
        v=weight(w,vec.WEIGHTS)
        cols.extend((w,lw) for lw in l[tuple(a-b for a,b in zip(mu,v))])
    rows=defaultdict(dict)
    for i,(w,lw) in enumerate(cols):
        for v in range(5):
            for slot,k in enumerate(w):
                mv=vec.vector_action(k,v,True)
                if mv:
                    dest=tuple(sorted(w[:slot]+(mv[0],)+w[slot+1:]))
                    add(rows,('raise',v,dest,lw),i,mv[1])
            for slot,k in enumerate(lw):
                m=sr(k,v)
                if m>=0:
                    dest=tuple(sorted(lw[:slot]+(m,)+lw[slot+1:]))
                    add(rows,('raise',v,w,dest),i,1)
        for k,j in combinations(range(3),2):
            a=3-k-j
            add(rows,('trace_p',w[a],lw),i,vector_metric2(w[k],w[j]))
            for vec_word,c in tbl.get((lw[k],lw[j],1),{}).items():
                add(rows,('trace_lambda',vec_word,w,lw[a]),i,c)
    chars=solve(len(cols),rows,1)
    return cols,rows,chars


@lru_cache(None)
def half(n,lo):
    out=defaultdict(list)
    for x in combinations(range(lo,lo+16),n):
        out[weight(x,gamma.W)].append(x)
    return out


def build_output(mu,nul):
    r=(7+mu[0])//2
    cols=[]
    left,right=half(r,0),half(7-r,16)
    for k,rs in left.items():
        as0=right.get(tuple(a-b for a,b in zip(mu,k)),())
        cols.extend(w+a for w in rs for a in as0)
    rows=defaultdict(dict)
    for i,w in enumerate(cols):
        for r in range(5):
            for slot,j in enumerate(w):
                dest=sr(j,r)
                if dest<0 or dest in w:continue
                word=w[:slot]+(dest,)+w[slot+1:]
                add(rows,(r,tuple(sorted(word))),i,gamma.sg(word))
    phases=solve(len(cols),rows,nul)
    return cols,rows,phases


def casimir4(w):
    return sum(a*(a+2*b) for a,b in zip(w,(9,7,5,3,1)))


def main():
    channels,p3,ext=inventory()
    tbl=gamma.load_gamma()
    result=[]
    for source,w,dim in channels:
        inp,irank,ik=build_input(w,tbl)
        out,orank,ok=build_output(w,dim)
        row=dict(lambda_irrep=source,lambda_dimension=reps.dimension(source),
                 exterior_irrep=w,exterior_dimension=reps.dimension(w),
                 exterior_casimir_scaled=casimir4(w),capacity=dim,
                 input_shape=[len(irank),len(inp)],output_shape=[len(orank),len(out)],
                 input_highest_by_prime=[
                     [[inp[i][0],inp[i][1],x] for i,x in sorted(k[0].items())]
                     for free,k in ik],
                 output_pivot_words_by_prime=[[out[i] for i in piv] for piv,k in ok],
                 rank_both_primes=[len(inp)-1,len(out)-dim])
        result.append(row)
        print(w,len(inp),len(out),len(ik[0][1][0]),'probes',row['output_pivot_words_by_prime'][0],flush=True,file=sys.stderr)
    print(json.dumps(dict(schema='raw-n8-m3-b5-channel-highest-probes-v1',
                          primes=[P,P2],p3_irreps=[dict(weight=k,multiplicity=m) for k,m in sorted(p3.items())],
                          all_exterior_irreps=[dict(weight=k,copies=m,casimir_scaled=casimir4(k)) for k,m in sorted(ext.items())],
                          channels=result,
                          scope='Exact character bounds and highest-space ranks. Coupled p,lambda input is tested in the actual dual cubic quotient; no dense tensor or raw rank scan.'),
                     separators=(',',':')))

if __name__=='__main__':
    main()
