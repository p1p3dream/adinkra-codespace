"""Count-seven (7,2) source. Restrict Cartan values first; cut by literal root rows."""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import p05_full32_cartan_85_joint_low_augmentation as A

def run(exe):
    S,B,L,cl,ct=A.S,A.B,A.L,A.cl,A.ct
    meter=S.Meter()
    meter.stage='stabilizer'
    g,n,r=3,7,2
    assert A.dim(g,n,r)==(41,14)
    WW={cl.sum_weight(x+y) for x in A.combinations_with_replacement((24,31),1)
                          for y in A.combinations_with_replacement((0,7),2)}
    words=cl.radical_masks(11)
    raw=sorted({(u,m) for u in range(256) if u.bit_count()%2==0 for w in WW
               for m in words.get(tuple(x+y for x,y in zip(w,L.weights[u])),())})
    assert len(raw)==9952
    keys=[(u,m) for u,m in raw if not L.spec(g,{(r,u,m):1})]
    rows=A.defaultdict(dict)
    for z,(rr,ss,sa,sr) in enumerate(L.acts):
        step={m:B.exterior(m,rr) for m in {m for u,m in keys}}
        meter.inc(sum(len(ss[u])+len(step[m])+bool(sa+2*sr) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in ss[u].items(): A.put(rows[z,v,m],i,int(c))
            for v,c in step[m].items(): A.put(rows[z,u,v],i,2*c)
            if sa+2*sr: A.put(rows[z,u,m],i,int(2*(sa+2*sr)))
    rows=sorted((x for x in rows.values() if x),key=len)
    mod=65521
    free,ms=A.modker(rows,len(keys),exe,mod)
    print('stabilizer',len(keys),len(free),meter.work,flush=True)
    for p in (65537,65497,65479,None):
        try:
            qq=[]
            for v in ms:
                x={i:A.small_recon(c,mod) for i,c in v.items()}
                d=lcm(*(t.denominator for t in x.values()))
                xi={i:int(c*d) for i,c in x.items()}
                if any(sum(c*xi.get(i,0) for i,c in eq.items()) for eq in rows): raise ValueError
                qq.append({keys[i]:c for i,c in xi.items() if c})
            break
        except ValueError:
            if p is None: raise
            ff,ys=A.modker(rows,len(keys),exe,p)
            assert ff==free
            h=pow(mod,-1,p)
            ms=[{i:x.get(i,0)+mod*((y.get(i,0)-x.get(i,0))*h%p) for i in x.keys()|y.keys()} for x,y in zip(ms,ys)]
            mod*=p
    meter.stage='root rows'
    cuts=[]
    roots=[]
    for z,(g0,(rad,spin)) in enumerate(L.products):
        t=any(sum(g0.get((i,j),0) for j in (8,15)) for i in range(16))+2*any(sum(g0.get((i,j),0) for j in (0,7)) for i in range(16))
        if t: roots.append((t,z,rad,spin))
    for t,z,rad,spin in sorted(roots,key=lambda x:x[:2]):
        if len(qq)==27:break
        @lru_cache(None)
        def wedge(m,rev):
            return B.exterior(m,rt if rev else rad)
        rt=cl.pc.transpose(rad); st=cl.pc.transpose(spin)
        def power(x,rev):
            for _ in range(t+1):
                y={}
                for (u,m),v in x.items():
                    s=(st if rev else spin)[u]; e=wedge(m,rev)
                    meter.inc(len(s)+len(e))
                    for b,c in s.items(): A.put(y,(b,m),int(c)*v)
                    for b,c in e.items(): A.put(y,(u,b),2*int(c)*v)
                x=y
            return x
        # Work on one column at a time. A nonzero powered output gives a
        # separating row, read on all columns by the literal transpose.
        orig=len(qq); kept=[]
        for x in qq:
            if not power(x,False): kept.append(x); continue
            # remaining columns are not yet known to satisfy this root
            kept.append(None)
        # Batch row elimination below uses only columns not killed by this root.
        ids=[i for i,a in enumerate(kept) if a is None]
        remaining=[qq[i] for i in ids]; passed=[v for v in kept if v is not None]
        while remaining and len(passed)+len(remaining)>27:
            x=remaining.pop()
            y=power(x,False)
            if not y: passed.append(x); continue
            k=next(iter(y))
            dual=power({k:1},True)
            def dot(v): return sum(c*v.get(s,0) for s,c in dual.items())
            den=dot(x)
            assert den==y[k] and den
            for i,v in enumerate(remaining):
                num=dot(v)
                if not num: continue
                a,b=F(num,den).as_integer_ratio()
                nv={k:b*h for k,h in v.items()}
                for k,h in x.items(): A.put(nv,k,-a*h)
                remaining[i]=nv
        qq=passed+remaining
        cuts.append((z,t,orig,len(qq),meter.work))
        print('root',cuts[-1],flush=True)
    assert len(qq)==27
    bank=[{(r,u,m):v for (u,m),v in x.items()} for x in qq]
    assert not any(L.spec(g,x) for x in bank)
    f=A.M.Coefficients()
    cw,nodes,orb=A.W.orbit(f); con=A.W.target_rows(f,cw,orb)[1]
    class CappedReader(A.J.Reader):
        def inc(self,amount):
            if self.work+amount+meter.work>A.CAP:
                raise S.Bound(('joint source transition cap',meter.work,self.work,amount))
            super().inc(amount)
    R=CappedReader(nodes,bank)
    eq=[]; piv=A.M.Echelon()
    for k,u,m,rr,v in A.J.rows(con,n,r):
        A.J.pivot_save(eq,piv,R.ev(v,u,m,rr),(k,u,m))
        if len(eq)==15:break
    meter.inc(R.work)
    rank,ker=cl.exact_kernel({i:{j:F(x) for j,x in enumerate(y) if F(x)} for i,(_,y) in enumerate(eq)},27)
    assert rank==15 and len(ker)==12
    bank=[L.lin(c,bank) for c in ker]
    assert all(bank)
    bind=dict(ghost=3,count=7,r=2,ideal=27,coefficient_kernel=12,contraction_rank=rank,basis_work=meter.work,
              stabilizer_nullity=len(free),raw_weight_coordinates=len(raw),trace_zero_coordinates=len(keys),
              cuts=cuts,contraction_pivots=eq,stabilizer_modulus=mod)
    p=A.P/'p05_full32_cartan_85_direct_n7r2-20261204-source-r2.json.gz'
    print('bank',A.pstore(p,bank,bind),meter.work,flush=True)
if __name__=='__main__':
    with TemporaryDirectory() as d:
        exe=str(Path(d)/'kernel')
        subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
        run(exe)
