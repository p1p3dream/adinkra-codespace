#!/usr/bin/env python3
"""Bounded genuine symmetric-traceless B8 highest blocks on the metric chart."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from fractions import Fraction
from math import prod
from time import monotonic
import json
import subprocess
import sys

import numpy as np

import p05_full32_metric_b8_scalar_block as B

S,T,D,W,P,I=B.S,B.T,B.D,B.W,B.P,B.I
WW,ROOTS,ACT,RAD=B.WW,B.ROOTS,B.ACT,B.RAD
push,ew=B.push,B.ew
ZERO=(0,)*5
VK=[ZERO]+[tuple(s*2 if i==j else 0 for i in range(5)) for j in range(5) for s in (-1,1)]


def inventory():
    spin=Counter(W.SIGNS)
    v=Counter(VK)
    tr=W.subtract(W.symmetric(VK,2),Counter({ZERO:1}))
    g3=W.subtract(W.symmetric(W.SIGNS,3),W.tensor(v,spin))
    rs=W.tensor(W.tensor(g3,spin),tr)
    assert sum(tr.values())==65
    ir=np.zeros((9,)*5,dtype=np.int64)
    for x,n in rs.items():
        ir[tuple((a+8)//2 for a in x)]=n
    ex=W.exterior(W.SIGNS,8)
    out=[]
    dim=0
    for h in combinations_with_replacement(range(4,-1,-1),5):
        r=W.mult(ir,h)
        if not r:continue
        e=W.mult(ex,h)
        dim+=r*B.dim(h)
        if e:
            d=tuple(2*x for x in h)
            out.append(dict(highest_weight=h,left_multiplicity=e,right_multiplicity=r,pairings=e*r,
                exterior_slice=W.coefficient(ex,d),
                right_slice_after_two_traces=W.coefficient(ir,d)))
    assert dim==sum(rs.values())==5632*32*65
    assert sum(x["pairings"] for x in out)==124
    return out



def boost_slice(H):
    """Weyl determinant at four transverse torus coordinates tending to one."""
    def determinant_row(l):
        out={}
        for j,a in enumerate(l):
            u=[c for k,c in enumerate(l) if k!=j]
            # 4 rows of derivative degrees 1, 3, 5, 7 form a Vandermonde.
            # A common row factorial cancels between numerator and denominator.
            c=(-1)**j*prod(u)*prod(y*y-x*x for x,y in combinations(u,2))
            out[a]=c
            out[-a]=-c
        return out
    rho=[9,7,5,3,1]
    a=determinant_row([2*h+r for h,r in zip(H,rho)])
    b=determinant_row(rho)
    res={}
    while a:
        d=max(a)
        q=d-9
        c=Fraction(a[d],b[9])
        assert c.denominator==1 and c>0 and q>=-2*H[0]
        res[q]=int(c)
        for j,z in b.items():
            v=a.get(q+j,0)-int(c)*z
            if v:a[q+j]=v
            elif q+j in a:del a[q+j]
    assert sum(res.values())==B.dim(H)
    return res


@lru_cache(None)
def dominant_mult(H):
    """Exact B5 Freudenthal multiplicities, storing dominant weights only."""
    from math import factorial
    h=H[0]
    ps=tuple(sum(H[:i+1]) for i in range(5))
    def possible(w):
        return all(sum(w[:i+1])<=a for i,a in enumerate(ps))
    rho=(9,7,5,3,1)
    def score(w):return sum((2*x+r)**2 for x,r in zip(w,rho))
    def dom(w):return tuple(sorted(map(abs,w),reverse=True))
    roots=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    for i,j in combinations(range(5),2):
        roots.extend(tuple(int(k==i)+sg*int(k==j) for k in range(5)) for sg in (-1,1))
    hs=score(H)
    weights=sorted((x for x in combinations_with_replacement(range(h,-1,-1),5) if possible(x)),key=score,reverse=True)
    assert weights[0]==H
    result={H:1}
    for w in weights[1:]:
        n=0
        for r in roots:
            wk=w
            while True:
                wk=tuple(x+y for x,y in zip(wk,r))
                d=dom(wk)
                if not possible(d):break
                n+=sum(x*y for x,y in zip(wk,r))*result[d]
        assert (8*n)%(hs-score(w))==0
        result[w]=8*n//(hs-score(w))
    def orbit(w):
        return factorial(5)*2**sum(bool(z) for z in w)//prod(factorial(n) for n in Counter(w).values())
    assert sum(orbit(w)*m for w,m in result.items())==B.dim(H)
    return result


@lru_cache(18000)
def unpack(w):
    vals=[]
    for _ in range(5):
        a=w%32
        if a>16:a-=32
        vals.append(a)
        w=(w-a)//32
    assert w==0
    return tuple(vals)


def weight_multiplicity(H,w):
    a=unpack(w)
    assert not any(x%2 for x in a)
    return dominant_mult(H).get(tuple(sorted((abs(x)//2 for x in a),reverse=True)),0)

def get_frame():
    # The scalar frame conventions without materializing new exterior panels.
    F=B.Frame()
    s=S.Source()
    G=np.asarray(s.G,dtype=np.int64)
    assert np.array_equal(np.transpose(G,(0,2,1)),G*np.asarray([-1]+[1]*10)[:,None,None])
    eta=np.diag([-1]+[1]*10).astype(np.int64)
    def vec(L):
        comm=(L@G-G@L).reshape(11,1024)
        vv=(G.reshape(11,1024)@comm.T)%P
        out=vv*pow(32,-1,P)%P
        assert np.array_equal(out.T@G.reshape(11,1024)%P,comm%P)
        return out
    hs=[G[0]@G[1],-I*(G[3]@G[9]),-I*(G[4]@G[6]),-I*(G[5]@G[7]),-I*(G[8]@G[10])]
    hvec=list(map(vec,hs))
    Y=np.empty((11,11),dtype=np.int64)
    for j,w in enumerate(VK):
        m=np.eye(11,dtype=np.int64)
        for mu,K in enumerate(hvec):
            for z in ({-2,0,2}-{w[mu]}):
                m=m@(K-z*np.eye(11,dtype=np.int64))%P
        ids=np.flatnonzero(np.any(m!=0,axis=0))
        assert len(ids)
        c=m[:,int(ids[0])]
        Y[:,j]=c*pow(int(c[np.flatnonzero(c)[0]]),-1,P)%P
        assert all(np.array_equal(K@Y[:,j]%P,z*Y[:,j]%P) for K,z in zip(hvec,w))
    Yi=T.inverse(Y)
    assert np.array_equal(Yi@Y%P,np.eye(11,dtype=np.int64))
    # Use the raw compact-transpose forms I on S and V, not the Lorentz
    # metric as the projection pairing. Both generate the same root adjoint.
    rv={}
    cks=[]
    for j,r in enumerate(ROOTS):
        L=F.X@F.roots[r]@F.Xi%P
        M=F.X@F.roots[-r]@F.Xi%P
        for spin in (L,M):
            assert np.array_equal(vec(spin.T),vec(spin).T)
        vl,vm=vec(L),vec(M)
        rv[r]=B.mat_list(Yi@vl@Y%P)
        rv[-r]=B.mat_list(Yi@vm@Y%P)
        cks.append(True)
    gv=Y.T@eta@Y%P
    cv=Y.T@Y%P
    assert np.all(np.count_nonzero(cv,axis=0)==1)
    vp=list(map(int,np.argmax(cv,axis=0)))
    vc=[int(cv[vp[i],i]) for i in range(11)]
    vpw=list(map(ew,VK))
    V2=list(combinations_with_replacement(range(11),2))
    vi=[vpw[i]+vpw[j] for i,j in V2]
    vd=[(tuple(sorted((vp[i],vp[j]))),vc[i]*vc[j]*pow(1 if i==j else 2,-1,P)%P) for i,j in V2]
    w2n={q:i for i,q in enumerate(V2)}
    vd=[(w2n[x],c) for x,c in vd]
    sg=[3,4,5,8]
    U=np.eye(32,dtype=np.int64)
    for a in sg:U=U@G[a]
    Uv=np.diag([-1 if a in sg else 1 for a in range(11)])
    assert all(np.array_equal(U@g@U,Uv[a,a]*g) for a,g in enumerate(G))
    Um=F.Xi@U@F.X%P
    Uvm=Yi@Uv@Y%P
    def monomial(a):
        assert np.all(np.count_nonzero(a,axis=0)==1)
        at=np.argmax(a,axis=0)
        return [(int(x),int(a[x,j])) for j,x in enumerate(at)]
    return F,dict(Y=Y,gv=gv,vector_root=rv,V2=V2,w2n=w2n,vweights=vi,vd=vd,adjoint=cks,
                  weyl_spin=monomial(Um),weyl_vector=monomial(Uvm))




class Frame:
    def __init__(self):
        self.F,self.geo=get_frame()
        f=self.F
        self.poly=defaultdict(list)
        for a,b,c in combinations_with_replacement(range(32),3):
            q=WW[a]+WW[b]+WW[c]
            for v in range(32):
                self.poly[q+WW[v]].append((a,b,c,v))
        self.vec_terms={}
        self.spin_terms={r:B.mat_list(a) for r,a in f.roots.items()}
        g=self.geo
        for r,L in g["vector_root"].items():
            self.vec_terms[r]=[]
            for u,v in g["V2"]:
                z={}
                for i,c in L[u]:
                    push(z,g["w2n"][tuple(sorted((i,v)))],c)
                for i,c in L[v]:
                    push(z,g["w2n"][tuple(sorted((u,i)))],c)
                self.vec_terms[r].append(z)
        et=np.diag([-1]+[1]*10).astype(np.int64)
        U=np.diag([0,0]+[4]*9)-36*pow(11,-1,P)%P*et
        assert np.trace(et@U)%P==0
        Zi=T.inverse(g["Y"])
        zz=Zi@U@Zi.T%P
        self.polar={j:int(zz[a,b])*(1+(a!=b))%P
                    for j,(a,b) in enumerate(g["V2"]) if zz[a,b]}
        assert len(self.polar)==6 and all(g["vweights"][j]==0 for j in self.polar)
        # One literal compact scalar: test all transverse planes, not just its weights.
        for a,b in combinations(range(2,11),2):
            v=np.zeros((11,11),dtype=np.int64)
            v[a,b]=1;v[b,a]=-1
            assert not np.any((v@U+U@v.T)%P)
        self._racts=lru_cache(maxsize=14000)(self._racts)
        self._rduals=lru_cache(maxsize=14000)(self._rduals)

    def act(self,k,r):
        return self._racts(k,r)

    def _racts(self,k,r):
        f,w=k[:4],k[4]
        result={(*x,w):n for x,n in B.sym_act(f,self.spin_terms[r]).items()}
        for x,n in self.vec_terms[r][w].items():push(result,(*f,x),n)
        return result

    def basis(self,w):
        return [(*k,j) for j,v in enumerate(self.geo["vweights"]) for k in self.poly[w-v]]

    def trace(self,k):
        f,w=k[:4],k[4]
        a,b=self.geo["V2"][w]
        for i,j in combinations(range(3),2):
            for mu,mat in enumerate(self.F.Qgamma):
                n=int(mat[f[i],f[j]])
                if n:yield (5,mu,f[3-i-j],f[-1],w),n
        d=int(self.geo["gv"][a,b])
        if d:yield (6,*f),d

    def _rduals(self,k):
        f,a=self.F.Rdual(k[:4])
        v,b=self.geo["vd"][k[4]]
        return (*f,v),a*b%P

    def arg(self,v):
        return {(*k,h):a*b%P for k,a in self.F.Ra(v).items() for h,b in self.polar.items()}


def highest(frame, h, m, right, path):
    w=ew(tuple(2*x for x in h))
    F=frame.F
    if right:
        inds=frame.basis(w)
    elif h[0]==2:
        inds=F.E_bywt[w]
    else:
        n=4-h[0]
        lo=defaultdict(list)
        for xs in combinations(RAD,n):
            lo[sum(WW[t] for t in xs)].append(sum(1<<t for t in xs))
        inds=[]
        for xs in combinations(ACT,8-n):
            z=sum(1<<t for t in xs)
            inds.extend(z|x for x in lo[w-sum(WW[t] for t in xs)])
    assert len(inds)<=13000, ("highest size",len(inds),right,h)
    rows=defaultdict(dict)
    for i,k in enumerate(inds):
        for j,r in enumerate(ROOTS):
            for y,c in (frame.act(k,r) if right else B.ext_act(k,F.up[j])).items():
                rows[j,y][i]=c
        if right:
            for y,c in frame.trace(k):push(rows[y],i,c)
    src=path/(("R" if right else "E")+"-highest.in")
    with src.open("w") as f:
        f.write(f"{len(inds)} {sum(bool(r) for r in rows.values())} {m}\n")
        for r in rows.values():
            if r:f.write(f"{len(r)} "+" ".join(f"{i} {n}" for i,n in r.items())+"\n")
    sink=src.with_suffix(".out")
    with src.open("r") as f,sink.open("w") as g:
        subprocess.run([str(path.parent/"solve")],stdin=f,stdout=g,check=True)
    h0,mi,*sol=sink.read_text().splitlines()
    n,nr,rank,ins,live,work,largest,det=map(int,h0.split())
    assert n==len(inds) and n-rank==len(sol)==m and det
    v=[list(map(int,k.split()))[1:] for k in sol]
    assert all(sum(x[i]*a for i,a in r.items())%P==0 for x in v for r in rows.values())
    vals=[{k:a for k,a in zip(inds,z) if a} for z in v]
    return vals,dict(weight_size=n,highest_multiplicity=m,row_count=nr,
        rank=rank,minor=det,sparse_entries=ins,work=work,
        input_sha256=D.T.hfile(src),output_sha256=D.T.hfile(sink),
        highest_supports=[len(x) for x in vals])


def decompose_label(L):
    word,u,v=L
    return ((*word,u+16), ((16,1),(18,I)) if v is None else ((v+16,1),))


def descendants(F,H,high,targets,right_budget):
    """Dependency closure for chart weights; release completed level pivots."""
    todo={w for w in targets if weight_multiplicity(H,w)}
    sizes={w:weight_multiplicity(H,w) for w in todo}
    stack=sorted(todo)
    for w in stack:
        for rt in ROOTS:
            p=w+rt
            if p not in sizes and weight_multiplicity(H,p):
                sizes[p]=weight_multiplicity(H,p)
                stack.append(p)
    out=[]
    echelon={}
    count=Counter()
    retained=0;peak=0
    def cap():
        if retained>2_000_000:
            raise RuntimeError(("R streaming retained entries cap",H,retained,len(out)))
    def admit(w,vec,prev,gen,dep):
        nonlocal retained,peak
        piv=echelon.setdefault(w,{})
        temp=vec.copy()
        while temp:
            k=min(temp)
            c=temp[k]
            if k not in piv:
                ci=pow(c,-1,P)
                piv[k]={i:v*ci%P for i,v in temp.items()}
                retained+=len(vec)+len(temp)
                cap()
                count[w]+=1;peak=max(peak,retained)
                out.append((w,vec,prev,gen,dep))
                return
            t=piv[k]
            right_budget[0]+=len(t)
            if right_budget[0]>15_000_000:
                raise RuntimeError(("R descendant elimination cap",H,len(out),retained))
            for j,z in t.items():push(temp,j,-c*z)
    top=ew(tuple(2*x for x in H))
    if not todo:return [],0,0
    assert top in sizes
    admit(top,high,-1,-1,0)
    for j,(w,v,a,g,dep) in enumerate(out):
        if w in echelon:
            assert count[w]==sizes[w],("R descendant rank drop",H,unpack(w),count[w],sizes[w])
            retained-=sum(map(len,echelon.pop(w).values()))
        for g0,rt in enumerate(ROOTS):
            child=w-rt
            if count[child]>=sizes.get(child,0):continue
            q={}
            for k,c in v.items():
                for n,d in F.act(k,-rt).items():push(q,n,c*d)
            admit(child,q,j,g0,dep+1)
        if w not in todo:
            out[j]=(w,None,a,g,dep)
            retained-=len(v)
    assert all(count[w]==n for w,n in sizes.items())
    return [(w,v,a,g) for w,v,a,g,d in out],sum(count[w] for w in todo),peak


def projection_form(frame,u,v):
    a=0
    for k,c in u.items():
        j,b=frame._rduals(k)
        a+=c*b*v.get(j,0)
    return a%P


def orthogonal_highs(F,raw):
    """Orthogonalize repeated isotypic copies before separate descent."""
    geo=F.geo
    def weyl(v):
        out={}
        for k,c in v.items():
            r=[geo["weyl_spin"][j] for j in k[:4]]
            x,y=[geo["weyl_vector"][j] for j in geo["V2"][k[4]]]
            inds=(*sorted(a for a,b in r[:3]),r[3][0],geo["w2n"][tuple(sorted((x[0],y[0])))])
            push(out,inds,c*x[1]*y[1]*prod(b for a,b in r))
        return out
    orig=[weyl(v) for v in raw]
    g=np.array([[projection_form(F,v,w) for w in orig] for v in raw],dtype=np.int64)
    assert g.T.tolist()==g.tolist()
    assert minor(g)["rank"]==len(raw)
    def pair(a,b):
        return int(a@g@b%P)
    old=np.eye(len(raw),dtype=np.int64)
    basis=[]
    piv=[]
    for j in range(len(raw)):
        for i in range(j,len(raw)):
            if pair(old[i],old[i]):
                old[[i,j]]=old[[j,i]]
                break
        else:
            i,k=next((i,k) for i,k in combinations(range(j,len(raw)),2) if pair(old[i],old[k]))
            old[i]=(old[i]+old[k])%P
            old[[i,j]]=old[[j,i]]
        a=old[j]
        val=pair(a,a)
        assert val
        for i in range(j+1,len(raw)):
            old[i]=(old[i]-pair(old[i],a)*pow(val,-1,P)%P*a)%P
        v={}
        for x,q in zip(a,raw):
            if x:
                for k,c in q.items():push(v,k,int(x)*c)
        basis.append(v)
        piv.append(val)
    assert np.array_equal((old@g@old.T)%P,np.diag(piv))
    return basis,dict(original_highest_copy_gram=g.tolist(),change_matrix=old.tolist(),unit_pivots=piv)


def block(F,m,path,labels):
    h=m["highest_weight"]
    t=monotonic()
    er,echeck=highest(F,h,m["left_multiplicity"],False,path)
    raw,rcheck=highest(F,h,m["right_multiplicity"],True,path)
    rr,change=orthogonal_highs(F,raw)
    highest_elapsed=monotonic()-t
    lengths=[]; retained=0; ndes=0; rb=[0]
    dims=boost_slice(h)
    data=list(map(decompose_label,labels))
    test=[F.F.Eadj(w) for w,_ in data]
    cols=[];extwork=0;extpeak=0;stats=[];cap_reason=None
    targets={sum(WW[i] for i in k[:4])+F.geo["vweights"][k[4]]
             for _,vl in data for v,z in vl for k in F.arg(v)}
    targets|={8-w for w in targets}
    wanted=sum(weight_multiplicity(h,w) for w in targets)
    # Streaming one orthogonal copy at a time gives exactly the same
    # characteristic-zero spanning space without a combined Gram cache.
    for r,right in enumerate(rr):
        try:
            R,ln,live=descendants(F,h,right,targets,rb)
        except RuntimeError as e:
            if not cols or "cap" not in str(e):raise
            cap_reason=str(e)
            break
        assert ln==wanted and len(R)<=sum(n for b,n in dims.items() if b>=4)
        lengths.append(ln)
        ndes+=len(R);retained=max(live,retained)
        by=defaultdict(list)
        for j,(w,v,*_) in enumerate(R):
            if v is not None:by[w].append(j)
        def dot(a,b):return projection_form(F,a,b)
        @lru_cache(None)
        def inv(w):
            return T.inverse(np.asarray([[dot(R[b][1],R[a][1]) for a in by[w]] for b in by[8-w]],dtype=np.int64))
        @lru_cache(None)
        def proj(v):
            q=F.arg(v)
            res={}
            W={sum(WW[i] for i in k[:4])+F.geo["vweights"][k[4]] for k in q}
            for w in sorted(W&by.keys()):
                u=by[w]
                a=[dot(q,R[b][1]) for b in by[8-w]]
                if any(a):
                    for j,z in zip(u,inv(w)@np.asarray(a,dtype=np.int64)%P):
                        if z:res[j]=int(z)
            return res
        requested=defaultdict(dict)
        for k,(_,vv) in enumerate(data):
            for v,c in vv:
                for j,d in proj(v).items():push(requested[j],k,c*d)
        # No right tensor is needed once the chart weights are contracted.
        trail=[(a,g) for _,_,a,g in R]
        del R
        proj.cache_clear();inv.cache_clear()
        need=set(j for j,v in requested.items() if v)
        for j in list(need):
            while trail[j][0]>=0:
                j=trail[j][0];need.add(j)
        tree=defaultdict(list)
        for j in sorted(need):tree[trail[j][0]].append(j)
        for i,e in enumerate(er):
            col=[0]*len(data)
            peak=0
            def visit(j,a,live):
                nonlocal extwork,extpeak,peak
                live+=len(a)
                peak=max(peak,live)
                if live>2_000_000:raise RuntimeError(("E sparse retained entries cap",h,(i,r),live))
                for k,c in requested.get(j,{}).items():
                    vee=test[k]
                    col[k]=(col[k]+c*sum(vee.get(u,0)*v for u,v in a.items()))%P
                for n in tree[j]:
                    q={}
                    L=F.F.down[trail[n][1]]
                    for u,v in a.items():
                        zz=B.ext_act(u,L)
                        extwork+=len(zz)
                        if extwork>15_000_000:raise RuntimeError(("E work cap",h,(i,r),n))
                        for w,z in zz.items():push(q,w,v*z)
                    visit(n,q,live)
            try:
                for j in tree[-1]:visit(j,e,0)
            except RuntimeError as exc:
                if not cols or "cap" not in str(exc):raise
                cap_reason=str(exc)
                break
            extpeak=max(extpeak,peak)
            cols.append(col)
            stats.append(dict(left=i,right=r,nonzero=sum(bool(x) for x in col),nodes=len(need),peak=peak))
        if cap_reason:break
    return cols,dict(E=echeck,R=rcheck,elapsed=monotonic()-t,highest_seconds=highest_elapsed,
                     R_descendants=ndes,R_chart_slice_per_copy=lengths,R_full_boost4_per_copy=dims[4],R_pivot_elimination_work=rb[0],
                     R_retained_sparse_entries=retained,E_moves=extwork,E_retained_path=extpeak,
                     R_copy_normalization=change,normalized_projection_pairings=stats,chart_divisor=1,
                     block_capped=cap_reason,complete=len(cols)==m["pairings"])


def minor(x):
    r,a,b,d=T.minor(x)
    return dict(rank=r,rows=a,cols=b,determinant=d)


def family(scalar):
    d=D.R.DIR/"p05_full32_metric_b8_fierz_family-20261203.json"
    assert D.T.hfile(d)==scalar["modular_top"]["bound_fierz_family_sha256"]
    j=json.loads(d.read_bytes())
    z=np.asarray(j["chart_M"],dtype=np.int64)
    return (z[:,3:]-36*pow(11,-1,P)%P*z[:,:3])%P


def rollup(cols,scalar):
    j=scalar["modular_top"]
    old=np.asarray([k for b in j["scalar_top_blocks"] for k in b["columns"]],dtype=np.int64).T
    r=np.asarray(j["corrected_r"],dtype=np.int64)
    fm=family(scalar)
    from p05_full32_metric_b8_fierz_family import kernel_mod
    S2=np.asarray(cols,dtype=np.int64).T
    chart=np.column_stack((old,S2))
    K=kernel_mod(chart[:7,:])
    L=chart@K%P
    Cf=np.column_stack((chart,fm))
    Kf=kernel_mod(Cf[:7,:])
    Lf=Cf@Kf%P
    tests=dict(symmetric=minor(S2),symmetric_diag=minor(S2[:7]),
          symmetric_with_trace_subtracted_controls=minor(np.column_stack((S2,fm))),
          trace_subtracted_controls=minor(fm),joint=minor(chart),joint_diag=minor(chart[:7]),
          joint_with_controls=minor(Cf),joint_with_controls_diag=minor(Cf[:7]),
          joint_with_controls_and_r=minor(np.column_stack((Cf,r))),
          joint_with_controls_cancelled=minor(Lf),
          joint_with_controls_cancelled_with_r=minor(np.column_stack((Lf,r))),
          joint_control_mod_kernel=Kf.tolist(),
          joint_with_r=minor(np.column_stack((chart,r))),joint_cancelled=minor(L),
          joint_cancelled_with_r=minor(np.column_stack((L,r))),joint_mod_kernel=K.tolist())
    return tests


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path)
    ap.add_argument("--weights",nargs="*")
    ap.add_argument("--inventory",action="store_true")
    ap.add_argument("--prefix",type=Path)
    ap.add_argument("--continue-on-cap",action="store_true")
    x=ap.parse_args()
    I=inventory()
    if x.inventory:
        print(json.dumps(I,indent=2))
        return
    assert x.workdir and x.weights
    poses={''.join(map(str,m["highest_weight"])):m for m in I}
    frame=Frame()
    root=x.workdir
    root.mkdir(parents=True,exist_ok=False)
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
        "p05_full32_metric_top_chart.cpp")),"-o",str(root/"solve")],check=True)
    c=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    f=D.R.DIR/"p05_full32_metric_b8_scalar_block-20261203.json"
    assert D.T.hfile(c)==S.CHART and D.T.hfile(f)=="ed2f4a801426cd591f13348dae40c75fcbe325ddeffc430ca44c273567d650c5"
    scalar=json.loads(f.read_bytes())
    labels=json.loads(c.read_bytes())["chart_rows"]
    out=dict(schema="P05-traceless-B8-highest-v1",chart_sha256=S.CHART,scalar_sha256=D.T.hfile(f),
             inventory=I,total=124,boost_allowed=117,primes=[P],normalized_traceless_polarization=frame.polar,
             blocks=[],capped=[])
    if x.prefix:
        p=json.loads(x.prefix.read_bytes())
        for row in p["inventory"]:
            if "right_slice_before_two_traces" in row:
                row["right_slice_after_two_traces"]=row.pop("right_slice_before_two_traces")
        assert p["scalar_sha256"]==out["scalar_sha256"] and p["inventory"]==json.loads(json.dumps(I))
        out["blocks"]=p["blocks"]
        out["capped"]=p.get("capped",[])
        assert not (set(x.weights)&{b["weight"] for b in out["blocks"]})
        out["prefix_sha256"]=D.T.hfile(x.prefix)
    for k in x.weights:
        assert poses[k]["highest_weight"][0]>=2
        tgt=root/k
        tgt.mkdir()
        print("starting",k,file=sys.stderr,flush=True)
        try:
            cols,info=block(frame,poses[k],tgt,labels)
        except RuntimeError as e:
            if not x.continue_on_cap or "cap" not in str(e):raise
            out["capped"].append(dict(weight=k,reason=str(e)))
            print("capped",k,str(e),file=sys.stderr,flush=True)
            (root/"progress.json").write_text(json.dumps(out,indent=2)+"\n")
            continue
        out["blocks"].append(dict(weight=k,columns=cols,proof=info))
        out["control_and_ranks"]=rank=rollup([c for b in out["blocks"] for c in b["columns"]],scalar)
        (root/"progress.json").write_text(json.dumps(out,indent=2)+"\n")
        print("completed",k,info,"ranks",{k:d["rank"] for k,d in rank.items() if isinstance(d,dict)},file=sys.stderr,flush=True)
        if max(rank["joint"]["rank"],rank["joint_with_controls"]["rank"])==42:break
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
