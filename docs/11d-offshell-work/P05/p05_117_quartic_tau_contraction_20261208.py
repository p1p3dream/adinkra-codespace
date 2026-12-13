"""Exact dual vector times four-form projected to the transverse three-form channel."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from p05_117_cubic_dual_line_20261208 import add
from p05_117_cubic_tau330_control_20261208 import matrix
def sg(t):return (-1)**sum(x>y for i,x in enumerate(t) for y in t[i+1:])
def clean(a):return {j:x for j,x in a.items() if x}
def act_vec(v,g):
    m={g:(g+1,1),g+6:(g+5,-1)} if g<4 else {4:(10,1),10:(9,-1)}
    u=defaultdict(int)
    for t,x in v.items():
        for i,b in enumerate(t):
            if b not in m:continue
            dest,s=m[b];q=t[:i]+(dest,)+t[i+1:]
            if len(set(q))==4:u[tuple(sorted(q))]+=x*s*sg(q)
    return clean(u)
def act_spin(v,g):
    u=defaultdict(int);hi=1<<(4-g);lo=hi>>1
    for m,x in v.items():
        r=m
        while r:
            b=(r&-r).bit_length()-1;r&=r-1
            if b&(hi|lo)!=hi:continue
            t=b-hi+lo
            if m>>t&1:continue
            u[m^(1<<b)^(1<<t)]+=x*(-1)**((m&((1<<b)-(2<<t))).bit_count())
    return clean(u)
def coordinates():
    piv={}; todo=[({(0,1,2,3):1},())]
    while todo:
        v,w=todo.pop();a=dict(v);b={w:Q(1)}
        while a:
            j=min(a);s=a[j]
            if j not in piv:
                piv[j]=({t:x/s for t,x in ((k,Q(y)) for k,y in a.items())},{l:x/s for l,x in b.items()})
                for g in range(5):
                    u=act_vec(v,g)
                    if u:todo.append((u,w+(g,)))
                break
            A,B=piv[j]
            for t,x in A.items():a[t]=a.get(t,0)-s*x
            for l,x in B.items():b[l]=b.get(l,0)-s*x
            a=clean(a);b=clean(b)
    assert len(piv)==330
    def express(t):
        a={tuple(sorted(t)):Q(sg(t))};b=defaultdict(int)
        while a:
            j=min(a);s=a[j];A,B=piv[j]
            for k,x in A.items():a[k]=a.get(k,0)-s*x
            a=clean(a)
            for l,x in B.items():b[l]+=s*x
        return clean(b)
    return [express((j,0,1,2)) for j in (5,6,7,8,9,10)]
def run():
    coeff=coordinates()
    rows,rd,orbs=matrix(4,2,(1,1,1,1,0));E={}
    for j in rd:add(E,{j:1})
    for r in sorted(rows.values(),key=len):add(E,r)
    images=[]
    for z in sorted(set(range(len(orbs)))-set(E)):
        v={z:Q(1)}
        for i in sorted(E,reverse=True):
            x=-sum(a*v.get(j,0) for j,a in E[i].items() if j!=i)
            if x:v[i]=x
        x0={m:s*x for j,x in v.items() for m,s in orbs[j].items()}
        @lru_cache(None)
        def low(w):return act_spin(low(w[:-1]),w[-1]) if w else x0
        u=defaultdict(int)
        for i,b in enumerate(coeff):
            slot=(1<<(4-i)) if i<5 else 0
            for word,f in b.items():
                for m,x in low(word).items():
                    if m>>slot&1:continue
                    n=m|(1<<slot)
                    u[n]+=f*x*(-1)**((m&((1<<slot)-1)).bit_count())
        images.append(clean(u));low.cache_clear()
    rows,rd,orbs=matrix(6,2,(1,1,1,0,0));read=set(rd);E={};F={};lifts=[]
    for w in images:
        used=set();v={}
        for j in rd:
            o=orbs[j];m=next(iter(o));x=o[m]*w.get(m^(1<<31),0)
            if x:v[j]=x
            for m,s in o.items():
                assert w.get(m^(1<<31),0)==s*x
                if x:used.add(m^(1<<31))
        assert used==set(w)
        lifts.append(v)
    for row in sorted(rows.values(),key=len):
        v={j:x for j,x in row.items() if j not in read};add(E,v)
        for i,vec in enumerate(lifts):
            x=sum(a*vec.get(j,0) for j,a in row.items())
            if x:v[len(orbs)+i]=x
        add(F,v)
    print('three cycle supports',list(map(len,images)),'unread/augmented',len(E),len(F))
if __name__=='__main__':run()
