"""Fraction-free sparse elimination with exact backward substitution."""

from collections import defaultdict
from fractions import Fraction
import heapq
from math import gcd, lcm


def primitive(row):
    if not row:
        return row
    g=gcd(*row.values())
    if row[min(row)]<0:
        g=-g
    return {j:c//g for j,c in row.items()} if g!=1 else row


def sparse_eliminate(rows,n):
    live=[]
    use=[set() for _ in range(n)]
    queue=[]
    for (i,r) in enumerate(rows):
        d=lcm(*(z.denominator for z in r.values()))
        v=primitive({j:int(d*x) for j,x in r.items() if x})
        live.append(v)
        if v:
            queue.append((len(v),i))
        for j in v:
            use[j].add(i)
    heapq.heapify(queue)
    pivots=[]
    while queue:
        size,k=heapq.heappop(queue)
        row=live[k]
        if not row or len(row)!=size:
            continue
        p=min(row,key=lambda v:(len(use[v]),v))
        c=row[p]
        for j in row:
            use[j].remove(k)
        row.pop(p)
        live[k]={}
        pivots.append((p,c,row))
        for h in sorted(use[p]):
            x=live[h]
            a=x[p]
            g=gcd(a,c)
            f,d=c//g,a//g
            y={u:f*v for u,v in x.items() if u!=p}
            for j,z in row.items():
                z=y.get(j,0)-d*z
                if z:
                    y[j]=z
                else:
                    y.pop(j,None)
            for j in x.keys()-y.keys():
                use[j].remove(h)
            for j in y.keys()-x.keys():
                use[j].add(h)
            live[h]=primitive(y)
            if y and len(y)!=len(x):
                heapq.heappush(queue,(len(y),h))
        assert not use[p]
    fs=sorted(set(range(n))-{p for p,_,_ in pivots})
    eq=[{} for _ in range(n)]
    for j in fs:
        eq[j][j]=Fraction(1)
    for k,p,row in reversed(pivots):
        col=defaultdict(Fraction)
        for j,a in row.items():
            s=Fraction(-a,p)
            for u,c in eq[j].items():
                col[u]+=s*c
        eq[k]={j:c for j,c in col.items() if c}
    return len(pivots),fs,eq
