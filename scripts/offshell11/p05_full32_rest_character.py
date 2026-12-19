"""Rest-frame character screen for a graded 32-charge oscillator, no Euler quotient."""
from collections import Counter
from itertools import permutations,product
from fractions import Fraction
import json

N=5
zero=(0,)*N
half=[u for u in product((-1,1),repeat=N) if u.count(-1)%2==0]
rho=(8,6,4,2,0)
weyl=[]
for p in permutations(range(N)):
    sign=(-1)**sum(p[i]>p[j] for i in range(N) for j in range(i+1,N))
    for flips in half:
        weyl.append((tuple(rho[p[i]]*flips[i]-rho[i] for i in range(N)),sign))
def mult(C,lam):
    return sum(s*C[tuple(x-y for x,y in zip(lam,d))] for d,s in weyl)
def dim(lam):
    f=Fraction(1)
    for i in range(N):
        for j in range(i+1,N):
            a,b=lam[i]+rho[i],lam[j]+rho[j]
            f*=Fraction(a*a-b*b,rho[i]**2-rho[j]**2)
    assert f.denominator==1
    return int(f)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def decomp(C):
    # Remove highest-weight characters implicitly using the Weyl denominator.
    dom=[k for k in C if k[0]>=k[1]>=k[2]>=k[3]>=abs(k[4])]
    m={k:mult(C,k) for k in dom}
    assert min(m.values())>=0
    assert sum(v*dim(k) for k,v in m.items())==sum(C.values())
    return {k:v for k,v in m.items() if v}
def build():
    C=[Counter({zero:1}),Counter()]
    for w in half:
        a,b=[Counter({add(k,w):v for k,v in row.items()}) for row in C]
        C=[C[0]+b,C[1]+a]
    assert [sum(a.values()) for a in C]==[32768,32768]
    m=[decomp(c) for c in C]
    targets=[("trace",0,zero),("traceless_metric",0,(4,0,0,0,0)),("three_form",0,(2,2,2,0,0))]
    for j in (-1,1):
        targets.extend([(f"spinor_{j}",1,(1,1,1,1,j)),(f"gamma_traceless_vector_spinor_{j}",1,(3,1,1,1,j))])
    vec=Counter()
    for i in range(5):
        for sign in (-1,1):vec[tuple(2*sign*int(i==j) for j in range(5))]=1
    def times_vec(c):
        v=Counter()
        for w in vec:
            for k,n in c.items():v[add(k,w)]+=n
        return v
    cv=[times_vec(c) for c in C]
    for q in range(2):assert sum(cv[q].values())==10*32768
    rows=[dict(name=n,parity=q,doubled_weight=k,dimension=dim(k),oscillator=m[q].get(k,0),
               oscillator_times_vector=mult(cv[q],k),reversed_oscillator=m[1-q].get(k,0))
          for n,q,k in targets]
    assert [r['dimension'] for r in rows]==[1,54,120,16,144,16,144]
    # Includes all complex irreducible Spin(10) multiplicities of dimension <=16.
    # For a spinorial multiplicity, use reversed Fock parity for tensor bosons.
    vv=list(vec)
    wedge=[add(w,v) for i,w in enumerate(vv) for v in vv[i+1:]]
    sym=[add(w,v) for i,w in enumerate(vv) for v in vv[i:]]
    sym.remove(zero)
    twists={}
    for label,weights,par in [("1",[zero],0),("10",list(vec),0),
                              ("16+",half,1),("16-",[tuple(-a for a in w) for w in half],1),
                              ("45",wedge,0),("54",sym,0)]:
        cs=[]
        for q in range(2):
            d=Counter()
            for w in weights:
                for k,n in C[q^par].items():d[add(k,w)]+=n
            cs.append(d)
        twists[label]=[mult(cs[q],k) for _,q,k in targets]
    assert twists["1"]==[r["oscillator"] for r in rows]
    assert twists["10"]==[r["oscillator_times_vector"] for r in rows]
    # Enumerate dominant weights by Dynkin label increments. Weyl dimensions
    # are nondecreasing in each label, giving a complete cutoff enumeration.
    fund=[(2,0,0,0,0),(2,2,0,0,0),(2,2,2,0,0),(1,1,1,1,-1),(1,1,1,1,1)]
    stack=[zero];seen=set();candidates=[]
    while stack:
        h=stack.pop()
        if h in seen:continue
        seen.add(h)
        if dim(h)>400:continue
        candidates.append(h);stack.extend(add(h,f) for f in fund)
    def tensor_rows(h):
        lamrho=add(h,rho)
        terms=Counter()
        for p in permutations(range(5)):
            sign=(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
            for flips in half:
                d=tuple(lamrho[p[i]]*flips[i]-rho[i] for i in range(5))
                terms[d]+=sign
        return [sum(s*C[q^(h[0]%2)][tuple(x-y for x,y in zip(k,d))] for d,s in terms.items()) for _,q,k in targets]
    census=[dict(weight=h,dim=dim(h),multiplicities=tensor_rows(h)) for h in sorted(candidates,key=lambda k:(dim(k),k))]
    for h,label in [(zero,"1"),(fund[0],"10"),(fund[1],"45"),(add(fund[0],fund[0]),"54")]:
        assert next(u["multiplicities"] for u in census if u["weight"]==h)==twists[label]
    # Number of independent literal B -> F charge channels. Multiply the
    # ordinary B highest weight by either chiral 16 using the Weyl numerator.
    channels=[]
    for name,_,h in targets[:3]:
        for chir,spin in [(1,half),(-1,[tuple(-j for j in w) for w in half])]:
            sc=Counter(spin)
            wt=add(h,rho);terms=Counter()
            for p in permutations(range(5)):
                sg=(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
                for f in half:
                    terms[tuple(wt[p[i]]*f[i]-rho[i] for i in range(5))]+=sg
            for dest,_,k in targets[3:]:
                n=sum(sg*sc[tuple(x-y for x,y in zip(k,d))] for d,sg in terms.items())
                if n:channels.append(dict(source=name,charge_chirality=chir,target=dest,count=n))
    # Refine the 120 test by exterior degree. Creation has + chirality,
    # contraction has - chirality for the chosen polarization.
    levels=[Counter({zero:1})]+[Counter() for _ in range(16)]
    for n,w in enumerate(half):
        for i in reversed(range(n+1)):
            levels[i+1].update({add(k,w):v for k,v in levels[i].items()})
    lamrho=add(fund[2],rho)
    shifts=[(tuple(lamrho[p[i]]*f[i]-rho[i] for i in range(5)),(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))) for p in permutations(range(5)) for f in half]
    bylevel={n:{j:count_at for j,a in enumerate(levels) if j%2==q and (count_at:=sum(sg*a[tuple(x-y for x,y in zip(k,d))] for d,sg in shifts))}
             for n,q,k in targets}
    assert [sum(bylevel[n].values()) for n,_,_ in targets]==next(c["multiplicities"] for c in census if c["dim"]==120)
    for c in channels:
        l=bylevel[c["source"]];r=bylevel[c["target"]];step=c["charge_chirality"]
        c["degree_pairs_not_excluded"]=[[j,j+step] for j in l if j+step in r]
    return dict(scope="Complex Spin(10) character on a timelike pre-Euler gauge fibre only.",target=rows,twisted_multiplicities=twists,irreducible_twists_through_400=census,ordinary_forward_channels=channels,twist120_exterior_levels=bylevel,
        oscillator_dimension_each_parity=32768,
        full_decomposition=[[[list(k),v,dim(k)] for k,v in sorted(a.items())] for a in m])
if __name__=='__main__':print(json.dumps(build(),indent=2))
