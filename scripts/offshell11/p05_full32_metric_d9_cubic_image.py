#!/usr/bin/env python3
"""Complete vector-image proof and systematic cubic-isotype D9 copy reads."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb,factorial,prod
from pathlib import Path
from time import monotonic
import json
import subprocess

import numpy as np

import p05_full32_metric_c10_theta_factor as T
import p05_full32_metric_c10_vector_dual_restart as N

J,X,V,B,S,P,W=T.J,T.X,T.V,T.V.B,T.S,T.V.P,T.W
D=T.D;GAP="c2d78cb18d4f3305a2421adefb2024d702622535982c2d9f8fcc7a59e04cf6b3"
FIT="c2a668ea485ac1f03af3502e751e874dbaa225a567e027389b5dd0bdfb7e5bda";Z=(0,0)
ROOTS,WW=V.ROOTS,V.WW
CAP=15_000_000


def half_mult(ar,H):
    """Weyl numerator coefficient with already doubled integral H."""
    from itertools import permutations
    rho=(9,7,5,3,1);l=0
    for p in permutations(range(5)):
        sg=(-1)**sum(p[i]>p[j] for i,j in combinations(range(5),2))
        for S in T.F.SIGNS:
            w=tuple(c+r-s*rho[i] for c,r,s,i in zip(H,rho,S,p))
            l+=sg*prod(S)*T.F.coefficient(ar,w)
    assert l>=0
    return l


def inventory(vdeg):
    F=T.F
    s=Counter(F.SIGNS);v=Counter(B.VK)
    r3=F.subtract(F.symmetric(F.SIGNS,3),F.tensor(v,s))
    u=v if vdeg==1 else F.subtract(F.symmetric(B.VK,3),v)
    r=F.tensor(r3,u)
    ar=np.zeros((4+2*vdeg,)*5,dtype=np.int64)
    for k,c in r.items():ar[tuple((i+ar.shape[0]-1)//2 for i in k)]=c
    lf=F.exterior(F.SIGNS,9)
    out=[]
    # Reuse the same possible right peak bound on the five coordinates.
    for H in combinations_with_replacement(range(2*vdeg+3,0,-2),5):
        R=half_mult(ar,H)
        if not R:continue
        L=half_mult(lf,H)
        if not L:continue
        out.append(dict(highest_doubled=H,left=L,right=R,ids=[[i,j] for i in range(L) for j in range(R)],
             exterior_slice=F.coefficient(lf,H),right_quotient_slice=F.coefficient(ar,H)))
    assert sum(len(q["ids"]) for q in out)==(5 if vdeg==1 else 20)
    return out


@lru_cache(None)
def dominant(H):
    rho=(9,7,5,3,1);h=tuple(int(2*i) for i in H)
    ps=tuple(sum(h[:i+1]) for i in range(5))
    def possible(w):
        return all(sum(w[:i+1])<=a for i,a in enumerate(ps))
    def score(w):
        return sum((a+b)**2 for a,b in zip(w,rho))
    def dom(w):
        return tuple(sorted(map(abs,w),reverse=True))
    roots=[tuple(2*int(i==j) for i in range(5)) for j in range(5)]
    roots.extend(tuple(2*int(i==k)+2*s*int(j==k) for k in range(5))
        for i,j in combinations(range(5),2) for s in (-1,1))
    weights=sorted((w for w in combinations_with_replacement(range(h[0],0,-2),5) if possible(w)),
                   key=score,reverse=True)
    assert weights[0]==h
    out={h:1};hs=score(h)
    for w in weights[1:]:
        v=0
        for rt in roots:
            z=w
            while True:
                z=tuple(a+b for a,b in zip(z,rt))
                d=dom(z)
                if not possible(d):break
                v+=sum(a*b for a,b in zip(z,rt))*out[d]
        q,r=divmod(2*v,hs-score(w));assert not r
        out[w]=q
    dim=sum(factorial(5)*32//prod(factorial(n) for n in Counter(w).values())*m for w,m in out.items())
    # Weyl dimension check via doubled coordinates.
    q=[x+y for x,y in zip(h,rho)]
    dd=prod(Q(a,b) for a,b in zip(q,rho))*prod(Q(q[i]**2-q[j]**2,rho[i]**2-rho[j]**2)
                                                              for i,j in combinations(range(5),2))
    assert dim==dd
    return out


def weight(H,w):
    q=B.unpack(w)
    if any(not x%2 for x in q):return 0
    return dominant(H).get(tuple(sorted(map(abs,q),reverse=True)),0)


def patch_weights():
    B.weight_multiplicity=weight
    V.F.weight_multiplicity=weight


def wsum(a):
    return sum(WW[j] for j in a)


def sf(a,b):
    return (*sorted(a),b)


def sym_action(k,L):
    out={}
    for j in range(len(k)):
        for i,c in L[k[j]]:
            B.push(out,tuple(sorted((*k[:j],i,*k[j+1:]))),c)
    return out


class Frame:
    def __init__(self,exact=False):
        # Reuse the already checked Cartan frame and Clifford/vector generators.
        self.base=V.Frame()
        self.F,self.geo=self.base.F,self.base.geo
        self.ax=[(int(j),int(self.F.a[j])) for j in np.flatnonzero(self.F.a)]
        self.poly=defaultdict(list)
        for k in combinations_with_replacement(range(32),3):
            self.poly[wsum(k)].append(k)
        self.wt=self.base.vweights
        self.T=list(combinations_with_replacement(range(11),3))
        self.wts={k:sum(self.wt[i] for i in k) for k in self.T}
        self.Vroots=self.geo["vector_root"]
        self.Sroots=self.base.spin_terms
        Y=self.geo["Y"]
        Yi=B.T.inverse(Y)
        k=Yi@np.array([1,-1]+[0]*9)%P
        el=Yi@np.array([-1,-1]+[0]*9)%P
        eta=np.diag([-1]+[1]*10)
        M=Yi@eta@Yi.T%P
        pp={}
        for i,j,K0 in product(range(11),repeat=3):
            t=tuple(sorted((i,j,K0)))
            B.push(pp,t,13*int(k[i])*int(k[j])*int(el[K0])-4*int(k[i])*int(M[j,K0]))
        gram=self.geo["gv"]
        tr=np.zeros(11,dtype=np.int64)
        for k,c in pp.items():
            for j,l in combinations(range(3),2):
                tr[k[3-j-l]]=(tr[k[3-j-l]]+int(gram[k[j],k[l]])*c)%P
        assert not tr.any() and all(self.wts[k]==-2 for k in pp)
        self.pol=pp
        for r in (*ROOTS[1:],*(-q for q in ROOTS[1:])):
            p={}
            for k,c in pp.items():
                for l,n in sym_action(k,self.Vroots[r]).items():B.push(p,l,c*n)
            assert not p
        self.dualS=list(zip(self.F.qp,self.F.qs))
        self.dualV=self.base.vd
        self.revS=self.geo["weyl_spin"];self.revV=self.geo["weyl_vector"]
        assert self.v_rev(pp)==pp
        arg={}
        for a,b,c in product(self.ax,repeat=3):
            B.push(arg,tuple(sorted((a[0],b[0],c[0]))),a[1]*b[1]*c[1])
        self.arg=arg

    def v_rev(self,p):
        out={}
        for k,c in p.items():
            A=[self.revV[j] for j in k]
            B.push(out,tuple(sorted(i for i,d in A)),c*prod(d for i,d in A))
        return out

    def basis(self,w):
        return [(*a,*b) for b,v in self.wts.items() for a in self.poly[w-v]]

    @lru_cache(16000)
    def act(self,k,rt):
        a,b=k[:3],k[3:]
        z={(*u,*b):v for u,v in sym_action(a,self.Sroots[rt]).items()}
        for t,c in sym_action(b,self.Vroots[rt]).items():B.push(z,(*a,*t),c)
        return z

    def trace(self,k):
        a,b=k[:3],k[3:]
        z={}
        for i,j in combinations(range(3),2):
            for mu,d in self.base.trace_support[a[i]][a[j]]:
                B.push(z,(5,mu,a[3-i-j],*b),d)
            c=int(self.geo["gv"][b[i],b[j]])
            if c:B.push(z,(6,*a,b[3-i-j]),c)
        return z

    @lru_cache(16000)
    def r_reverse(self,k):
        a=[self.revS[i] for i in k[:3]]
        b=[self.revV[i] for i in k[3:]]
        return (*sorted(i for i,c in a),*sorted(i for i,c in b)),prod(c for _,c in a+b)%P

    @lru_cache(16000)
    def r_dual(self,k):
        a=[self.dualS[i] for i in k[:3]]
        b=[self.dualV[i] for i in k[3:]]
        v=prod(c for _,c in a+b)*prod(factorial(q) for q in Counter(k[:3]).values())*prod(
              factorial(q) for q in Counter(k[3:]).values())*pow(36,-1,P)%P
        return (*sorted(i for i,c in a),*sorted(i for i,c in b)),v

    def contravariant_evaluation(self,q):
        out={}
        for a,c in q.items():
            for b,t in self.pol.items():
                r,s=self.r_reverse((*a,*b))
                i,v=self.r_dual(r)
                B.push(out,i,c*t*s*v)
        return out


def exterior9(w,H):
    n=(9-H[0])//2
    # V.ext_split does not assume an exterior degree.
    lo=V.ext_split(n)
    ans=[]
    for a in combinations(range(16,32),9-n):
        ans.extend(sum(1<<i for i in a)|q for q in lo.get(w-wsum(a),()))
    return ans


def highest(f,m,right,root):
    H=m["highest_doubled"];w=B.ew(H)
    L=f.basis(w) if right else exterior9(w,H)
    assert right or len(L)==m["exterior_slice"]
    if len(L)>13000:raise RuntimeError(("highest slice cap",H,right,len(L),13000))
    rows=defaultdict(dict)
    for i,k in enumerate(L):
        for j,r in enumerate(ROOTS):
            for a,c in (f.act(k,r) if right else B.B.ext_act(k,f.F.up[j])).items():
                rows[j,a][i]=c
        if right:
            for a,c in f.trace(k).items():rows[a][i]=c
    n=m["right" if right else "left"]
    path=root/("".join(map(str,H)))
    path.mkdir(exist_ok=True)
    src=path/("R.in" if right else "E.in")
    with src.open("w") as out:
        out.write(f"{len(L)} {len(rows)} {n}\n")
        for q in rows.values():
            out.write(str(len(q))+" "+" ".join(f"{i} {c}" for i,c in q.items())+"\n")
    d=subprocess.run([str(root/"solve")],input=src.read_bytes(),capture_output=True)
    if d.returncode:raise RuntimeError(("highest solver cap",H,right,d.returncode,d.stderr.decode(),V.L.digest(src)))
    out=src.with_suffix(".out");out.write_bytes(d.stdout)
    a,p,*z=d.stdout.decode().splitlines()
    n0,nr,rk,ins,live,work,l,unit=map(int,a.split())
    assert n0==len(L) and nr==len(rows) and n0-rk==len(z)==n and unit
    r=[list(map(int,v.split())) for v in z]
    assert all(sum(v[i+1]*c for i,c in q.items())%P==0 for q in rows.values() for v in r)
    H=[{k:c for k,c in zip(L,v[1:]) if c} for v in r]
    return H,dict(size=n0,rank=rk,rows=nr,work=work,unit=unit,pivot_history=p,
              input=V.L.digest(src),output=V.L.digest(out),pivot_free=[v[0] for v in r],supports=list(map(len,H)))


def packets(f,labels):
    g=V.L.LiteralWeyl(f)
    groups=defaultdict(dict);ans=[]
    for k,c in f.arg.items():groups[wsum(k)-2][k]=c
    for i,w in enumerate(labels):
        ep=defaultdict(dict)
        for m,c in f.F.Eadj(w).items():
            assert m.bit_count()==9
            ep[wsum(B.T.subsets(m))][m]=c
        for w in sorted(ep.keys()&groups.keys()):
            d,ops,M,Mi=g.transport(w)
            Q0={}
            for k,c in groups[w].items():
                u=[M[j] for j in k]
                B.push(Q0,tuple(sorted(i for i,_ in u)),c*prod(s for _,s in u))
            P0=g.exterior_covector(ep[w],M)
            assert g.exterior_covector(P0,Mi)==ep[w]
            ans.append((i,w,d,Q0,P0,ops))
    return ans


def native(f,plan,e,rr,ps,exe,nrows,packet):
    # N.ext_control is exterior-degree agnostic; no old column is read.
    j,bra,val=N.ext_control(f,plan,e,rr)
    raw=sum(map(len,rr.values()))+len(bra)
    with packet.open("w") as f0:
        f0.write(f"{len(plan.path)} {nrows+1} {len(e)} {raw}\n")
        for r in ROOTS:
            for d in B.B.mat_list(f.F.roots[-r].T):
                f0.write(str(len(d))+" "+ " ".join(f"{i} {c}" for i,c in d)+"\n")
        for _,p,g in plan.path:f0.write(f"{p} {g}\n")
        for m,c in sorted(e.items()):f0.write(f"{m} {c}\n")
        for m,c in bra.items():f0.write(f"{nrows} {j} {m} {c}\n")
        for (i,j),r in sorted(rr.items()):
            for m,c in sorted(r.items()):f0.write(f"{i} {j} {m} {c}\n")
    with packet.open("rb") as fi:
        a=subprocess.run([exe,"9"],stdin=fi,capture_output=True,check=True)
    lines=a.stdout.decode().splitlines()
    state,*x=lines[0].split()
    stats=dict(zip(("moves","memo","hits","processed_queries"),map(int,x[:4])))
    ret=dict(status=state,stats=stats,input=V.L.digest(packet),check=val,queries=raw)
    if state!="ok":
        ret["cap_node"],ret["cap_mask"]=map(int,x[4:])
        return None,ret
    d=list(map(int,lines[1].split()))
    assert len(d)==nrows+1 and d[-1]==val
    return d[:-1],ret


def data():
    d=D.S.D.R.DIR
    f=d/"p05_full32_metric_c10_theta_factor-20261203.json"
    g=d/"p05_full32_metric_c10_stripped_support-20261203.json"
    assert V.L.digest(f)==FIT and V.L.digest(g)==GAP
    a=json.loads(f.read_text());b=json.loads(g.read_text())
    words=[];Y=[];C=[]
    for w,y,c in zip(a["words"],a["exact_source"],a["columns_by_row"]):
        sign=-(-1)**w.index(5)
        words.append(tuple(i for i in w if i!=5))
        Y.append(W.sm(sign,S.D.gaussian(y)))
        C.append([W.sm(sign,S.D.gaussian(v)) for v in c])
    for q in b["block"]["base_representative_reads"]:
        if q["forced_zero"]:continue
        words.append(tuple(q["rep"]));Y.append(S.D.gaussian(q["source"]))
        C.append(list(map(S.D.gaussian,q["factored_columns"])))
    assert len(words)==len(set(words))==39
    return words,Y,C


def main():
    p=ArgumentParser(description=__doc__);p.add_argument("work",type=Path)
    z=p.parse_args();t=monotonic()
    z.work.mkdir(exist_ok=False)
    words,Y,C=data()
    base=T.linear(C,Y,())
    assert not base["source_in_span"]
    # The vector domain is 5 with q0-kernel 2. Three exact independent
    # known vector images saturate it before any new highest solve.
    exact_vec=T.linear([r[:4] for r in C],[Z]*len(C),[])
    assert exact_vec["rank"]==3 and exact_vec["pivot_columns"]==[1,2,3]
    pivcols=base["pivot_columns"]
    old=[list(q) for q in zip(*C)]
    oldmat=np.array([[D.mod(v) for v in q] for q in C],dtype=np.int64)
    x=B.minor(oldmat)
    assert x["rank"]==base["rank"] and x["cols"]==pivcols
    prior=x["rows"]
    Qr=[]
    for c in C:
        fit=X.membership([[C[i][j] for j in pivcols] for i in prior],[c[j] for j in pivcols])
        assert fit["source_in_span"]
        q=[S.D.gaussian(a) for a in fit["exact_combination_on_pivot_rows"]]
        assert all(T.sumz(X.mul(a,C[i][j]) for a,i in zip(q,prior))==c[j] for j in range(6))
        Qr.append(q)
    source=[D.mod(v) for v in Y];res=J.quotient(source,Qr,prior)
    assert any(res)
    patch_weights()
    inv1=inventory(1)
    inv3=inventory(3)
    f=Frame();ps=packets(f,words)
    unique,back=J.packet_compress(ps)
    for q in inv3:
        H=tuple(Q(a,2) for a in q["highest_doubled"])
        d=V.estimate(H,ps);q["preflight"]=d
        q["cost"]=d[0]*q["exterior_slice"]
    inv3.sort(key=lambda q:(q["exterior_slice"]>13000,q["cost"],q["highest_doubled"]))
    out=dict(schema="p05-d9-vector-complete-cubic-fixed-block-v1",fit=FIT,
             gap=GAP,words=words,exact_source=[D.stringify(v) for v in Y],
             old_columns_by_row=[[D.stringify(x) for x in r] for r in C],
             complete_vector=dict(domain=5,kernel=2,image=3,rank3_certificate=exact_vec,inventory=inv1),
             cubic_inventory=inv3,old_family_rank=base["rank"],old_pivot_rows=prior,
             exact_quotient=[[D.stringify(x) for x in v] for v in Qr],
             modular_quotient_source=res,
             packets=len(ps),unique_right=len(unique),blocks=[],new_basis=[],target_hit=False)
    receipt=z.work/"receipt.json"
    def save():
        out["seconds"]=monotonic()-t
        tmp=receipt.with_suffix(".part");tmp.write_text(json.dumps(out,indent=2)+"\n");tmp.replace(receipt)
    save()
    import shutil
    fresh=Path(__file__).with_name("p05_full32_metric_c10_dual_read.cpp")
    for c,exe in ((fresh,"dual"),(Path(__file__).with_name("p05_full32_metric_top_chart.cpp"),"solve")):
        subprocess.run(["clang++","-O3","-std=c++17",c,"-o",z.work/exe],check=True)
    basis=[]
    for q in inv3:
        H=tuple(Q(a,2) for a in q["highest_doubled"])
        nm="".join(map(str,q["highest_doubled"]))
        block=dict(weight_doubled=q["highest_doubled"],evaluated=[])
        out["blocks"].append(block)
        save()
        if not q["preflight"][0]:
            block["weight_support_zero"]=q["ids"];continue
        try:
            e,lc=highest(f,q,False,z.work);r,rc=highest(f,q,True,z.work)
            block["highest"]=[lc,rc]
            plan=V.F.FactoredPlan(f,H,{v[2] for v in unique})
            trail=plan.path
            rf=z.work/(nm+"-tree.json")
            rf.write_text(json.dumps(trail)+"\n")
            block["tree_sha256"]=V.L.digest(rf)
            for j,k in enumerate(r):
                rr,rp=J.right_read(f,plan,k,ps,unique,back)
                cov=N.zero_support(ps,plan,rr)
                for i,h in enumerate(e):
                    vec,meta=native(f,plan,h,cov,ps,str(z.work/"dual"),len(words),
                                    z.work/(nm+f"-{i}-{j}.in"))
                    a=dict(id=[i,j],right=rp,left=meta)
                    block["evaluated"].append(a)
                    if vec is None:
                        raise RuntimeError(("cubic dual cap",q["highest_doubled"],[i,j],meta))
                    v=J.quotient(vec,Qr,prior)
                    gain,p,_=J.admit(v,basis)
                    a.update(full=vec,quotient=v,pivot=p)
                    if gain:out["new_basis"].append([*q["highest_doubled"],i,j])
                    out["target_hit"]=not any(J.reduce2(res,basis)[0])
                    save()
                    if out["target_hit"]:break
                if out["target_hit"]:break
        except (RuntimeError,subprocess.CalledProcessError) as err:
            out["first_cap"]=str(err);break
        finally:save()
        if out["target_hit"]:break
    save()
    print(json.dumps({k:out.get(k) for k in ("new_basis","target_hit","first_cap","seconds")},indent=2))


if __name__=="__main__":
    main()
