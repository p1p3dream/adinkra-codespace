from itertools import combinations
from collections import defaultdict
from functools import lru_cache
P=65521
# slot b has plus on i if bit 4-i set.
wt=[tuple(2*((b>>(4-i))&1)-1 for i in range(5)) for b in range(32)]
def mask(t): return sum(1<<b for b in t)
@lru_cache(None)
def packets(start,k):
    a=defaultdict(list)
    for t in combinations(range(start,start+16),k):
        w=tuple(map(sum,zip(*(wt[b] for b in t)))) if k else (0,)*5
        a[w].append(mask(t))
    return a
def basis(k, weight):
    out=[]
    for h in range(k+1):
        aa=packets(0,h); bb=packets(16,k-h)
        if len(aa)>len(bb): aa,bb=bb,aa
        for w,ms in aa.items():
            rs=bb.get(tuple(a-b for a,b in zip(weight,w)),())
            out.extend(m|r for m in ms for r in rs)
    return sorted(out)
def move(b,i):
    if i==4: return b+1 if not b&1 else -1
    hi=1<<(4-i); lo=hi>>1
    return b+hi-lo if (b & (hi+lo))==lo else -1
def up(m,i):
    for b in range(32):
        if not(m>>b&1): continue
        t=move(b,i)
        if t<0 or m>>t&1: continue
        yield m^(1<<t)^(1<<b), (-1)**((m & ((1<<t)-(2<<b))).bit_count())
def action(m,i,power):
    d={m:1}
    for _ in range(power):
        u=defaultdict(int)
        for a,x in d.items():
            for b,y in up(a,i):u[b]+=x*y
        d={b:x for b,x in u.items() if x}
    return d
def addrow(E,v):
    v={i:x%P for i,x in v.items() if x%P}
    while v:
        i=min(v)
        if i not in E:
            inv=pow(v[i],-1,P); E[i]={j:x*inv%P for j,x in v.items()};return
        f=v[i]
        for j,x in E[i].items():
            z=(v.get(j,0)-f*x)%P
            if z:v[j]=z
            else:v.pop(j,None)
def run(k,l,mu):
    M=basis(k,tuple(2*x-l for x in mu))
    E={};rows=defaultdict(dict)
    for col,m in enumerate(M):
        for i in range(5):
            for n,c in action(m,i,(l+1) if i==4 else 1).items():rows[i,n][col]=c
    for v in sorted(rows.values(),key=len):addrow(E,v)
    rk=len(E)
    for j,m in enumerate(M):
        if m>>31: addrow(E,{j:1})
    return (len(M), rk, len(E), len(M)-rk, len(E)-rk)
if __name__=='__main__':
    for P in (65521, 65519):
        for k,l,expected in [(7,3,(2277,2267,2272,10,5)),(6,4,(74,69,69,5,0))]:
            got=run(k,l,(1,1,1,0,0))
            assert got==expected,(P,k,got)
            print(P,k,l,got)
