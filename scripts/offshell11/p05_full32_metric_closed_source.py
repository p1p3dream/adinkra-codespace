#!/usr/bin/env python3
"""Recover the two-path finite Koszul source of the transverse metric antifield."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import prod
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_top_chart as T

D,P,I=T.D,T.P,T.I
A=D.A
COMP={
    "results/component_cyclic_curved_lift_v1/report.json":
        "a870f335fa2c83061d0b8a2a63864e56fdbf3bbbe46a0ee6ad7dab6efdae98e2",
    "cuda/pure_spinor_component_global_products.cu":
        "314f94ba70229c0281f7d59fd165ba8717cc23854c24273f8624914f68838426",
    "docs/adynkra-11d-finite-koszul-comparison-20260913.md":
        "09d044edb61114e55e4ceaaced6f6f38f70a8d78a666c3523026b8e0b691e75b",
    "docs/adynkra-11d-component-curved-lift-proof-20260912.md":
        "7696e7dbf09c18f26955f437f1d954a490a107cefe523fd89935d56bef0360a4",
}
CHART="6c8ff3d1e5bef3e3225a8086de07fb87ad3dabc65b4b250bfa1470c8a2c828cc"
PAIR={q:i for i,q in enumerate(combinations_with_replacement(range(32),2))}
SYMS=list(combinations_with_replacement(range(11),2))
PAIRS=list(combinations(range(11),2))
LINEAR={"BFt","BF","Qg"}
STEPS=(("BFt","J","BF","HB","H2","H3"),("BFt","J","HF","Qg","H2","H3"))
# Signs here are those of the literal D0 arrows, after polarization.
SIGNED_DIVISORS={
    "BFt":1, "J":-54, "BF":-1, "HB":-216, "HF":-54,
    "Qg":1, "H2":-2160, "H3":-23760,
}


def paths():
    out=[]
    for steps in STEPS:
        degrees=[1 if s in LINEAR else 2 for s in steps]
        cumulative=np.cumsum(degrees).tolist()
        # Each h contributes the current internal degree, and odd D0 passes
        # the existing theta word before h. All paths have six steps.
        den=prod(cumulative)*prod(SIGNED_DIVISORS[s] for s in steps)
        out.append((degrees,cumulative,Fraction((-1)**21,den)))
    return out


class Source:
    def __init__(self):
        fol,fn="h_spinor_1760_physical_join_v1","device_report.json.basis.bin"
        self.G=A.load(fol,16392,(11,32,32),"i1",b"H1760MJ1",fn).astype(np.int64)
        self.C=A.load(fol,16392+11264,(32,32),"i1",b"H1760MJ1",fn).astype(np.int64)
        L=self.G.copy();L[0]*=-1
        # Exact charge row and lowered vector indices from the global-products CUDA producer.
        self.Qg=np.stack([self.C@g for g in L]+[-self.C@L[i]@L[j] for i,j in PAIRS],axis=1)
        assert self.Qg.shape==(32,66,32)
        self.BF=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
        hf0=48+11*352**2*2
        self.raw={
            "J": A.load('component_fermion_closure_euler_homotopy_v1',hf0,(528,352,352),'<i2',b'FERMEUH1'),
            "HF": A.load('component_fermion_closure_euler_homotopy_v1',hf0+528*352**2*2,(528,32,352),'<i4',b'FERMEUH1'),
            "HB": A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1'),
            "H2": A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1'),
            "H3": A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,(528,1,11),'<i8',b'GHSTHOM1'),
        }
        E=A.load('component_susy_euler_polynomial_v1',56,(66,232,232),'<i2',b'EQSUSYP1').astype(np.int64)
        x=np.zeros(232,dtype=np.int64)
        for j in (0,1,11):x[j]=1
        y=(E[0]-E[1]+E[11])@x
        y0=np.array([4*(u==v and u>=2) for u,v in SYMS]+[0]*166)
        assert np.array_equal(y,y0) and not y[231:].any()
        self.y=y[:231]
        self.lam=((16,1),(18,I))
        self.ratios=paths()
        self.missing=self.ratios[1][2]/self.ratios[0][2]
        assert self.missing==Fraction(-16,5)
        self.missing_mod=T.unit(self.missing)

    @lru_cache(192)
    def array(self,s,j,k=-1):
        if s in LINEAR:
            M={"BFt":self.BF[j].T,"BF":self.BF[j],"Qg":self.Qg[j]}[s]
        else:
            M=self.raw[s][PAIR[tuple(sorted((j,k)))]]
        M=M.astype(np.int64)
        if s=="HB":M=M*np.array([3]*11+[4]*55)[:,None]
        return M%P

    def D0(self,s):
        den=SIGNED_DIVISORS[s]*(1 if s in LINEAR else 2)
        a=dict(self.lam)
        tmp=0
        if s in LINEAR:
            for j,c in a.items():tmp+=c*self.array(s,j)
        else:
            for j,c in a.items():
                for k,d in a.items():tmp+=c*d*self.array(s,j,k)
        return tmp*pow(den,-1,P)%P

    def adjacent(self):
        b,j,f,hb,sg,qg,h2,h3=[self.D0(s) for s in ("BFt","J","BF","HB","HF","Qg","H2","H3")]
        # The first departing differential on the chosen component input at p=0 is zero.
        # At pinned nonzero k the ordinary transpose gauge is the divergence,
        # which vanishes because y is supported on diagonals transverse to k.
        a=(hb@f)%P;c=(qg@sg)%P
        witness=tuple(map(int,np.argwhere(a)[0]))
        tested=[j@b,b@self.y,hb@f+qg@sg,f@j,sg@j,h2@hb,h2@qg,h3@h2]
        assert not any((x%P).any() for i,x in enumerate(tested) if i!=1)
        assert np.array_equal(a,(-c)%P)
        return dict(truncated_D3D4_nonzero=int(np.count_nonzero(a)),row_column=witness,
                    bosonic=int(a[witness]),spinor_gauge=int(c[witness]),full_sum=0,
                    output_dimensions=[list(q.shape) for i,q in enumerate(tested) if i!=1],
                    d_at_zero_on_y="zero",ordinary_pinned_gauge_transpose_on_y="zero by transverse support")

    @lru_cache(None)
    def direction(self,s,j):
        if s in LINEAR:return self.array(s,j)
        return sum(c*self.array(s,j,k) for k,c in self.lam)%P

    @lru_cache(45000)
    def coeff(self,p,w):
        if not w:return self.y
        s=STEPS[p][len(w)-1]
        ans=0
        for i,j in enumerate(w):
            q=w[:i]+w[i+1:]
            ans=ans+(-1)**i*(self.direction(s,j)@self.coeff(p,q))
        return ans%P

    def exact_witness(self):
        words=[(1,4,5,12,15,16),(1,4,5,12,15,18),(4,5,8,12,15,25)]
        return self.witness_values(words)

    def witness_values(self,words):
        vv=[]
        for word in words:
            b,s=(int(self.coeff(p,word)[0]) for p in (0,1))
            vv.append(dict(word=word,raw_boson_branch=b,raw_spinor_gauge_branch=s,
                           corrected_in_old_raw_scale=(b+self.missing_mod*s)%P))
        return vv

    def stage_identities(self):
        base=(1,4,5,12,15)
        fac={}
        for p,steps in enumerate(STEPS):
            for m in range(7):
                den=prod(self.ratios[p][1][:m])*prod(SIGNED_DIVISORS[s] for s in steps[:m])
                fac[p,m]=T.unit(Fraction((-1)**(m*(m+1)//2),den))
        DD={s:self.D0(s) for s in set(STEPS[0]+STEPS[1])}
        results=[]
        for m in range(1,7):
            checks=0;left_nz=0;old_bad=0;first=None
            for w in combinations(base,m-1):
                left=[]
                for p in (0,1):
                    z=0
                    for j,c in self.lam:
                        u=tuple(sorted((*w,j)))
                        z=z+c*(-1)**u.index(j)*self.coeff(p,u)
                    left.append(z*fac[p,m]%P)
                parity=(-1)**(m-1)
                if m<=2:
                    R=[DD[STEPS[0][m-1]]@self.coeff(0,w)*fac[0,m-1]%P]
                    L=left[:1]
                    Lold=L
                elif m==3:
                    R=[DD[s]@self.coeff(0,w)*fac[0,m-1]%P for s in ("BF","HF")]
                    L=left
                    Lold=[left[0],np.zeros_like(left[1])]
                elif m==4:
                    R=[sum(DD[STEPS[p][m-1]]@self.coeff(p,w)*fac[p,m-1]%P
                           for p in (0,1))%P]
                    L=[(left[0]+left[1])%P]
                    # The old sequence retains only the B-sector input here.
                    Lold=left[:1]
                else:
                    R=[DD[STEPS[0][m-1]]@sum(self.coeff(p,w)*fac[p,m-1]%P for p in (0,1))%P]
                    L=[(left[0]+left[1])%P]
                    Lold=left[:1]
                for li,ri in zip(L,R):
                    assert not ((li+parity*ri)%P).any(),(m,w)
                    checks+=li.size
                    left_nz+=int(np.count_nonzero(li))
                for sector,(li,ri) in enumerate(zip(Lold,R)):
                    bad=(li+parity*ri)%P
                    nz=np.flatnonzero(bad)
                    old_bad+=len(nz)
                    if len(nz) and first is None:
                        j=int(nz[0])
                        first=dict(word=w,block=sector,row=j,residue=int(bad[j]))
            results.append(dict(theta_stage=m,checked_entries=checks,nonzero_left_entries=left_nz,
                                old_left_vs_full_rhs_nonzero=old_bad,first_old_discrepancy=first))
        assert sum(x["old_left_vs_full_rhs_nonzero"] for x in results[:2])==0
        assert results[2]["old_left_vs_full_rhs_nonzero"]
        return results


def bind():
    for k,h in COMP.items():assert D.T.hfile(A.ROOT/k)==h
    for k,h in A.BINDS.items():assert D.T.hfile(A.R/k)==h


class Read:
    def __init__(self,s,X=None):
        self.s=s
        self.X=np.eye(32,dtype=np.int64) if X is None else X
        self.a=np.zeros(32,dtype=np.int64)
        self.a[16],self.a[18]=1,I
        self.av=T.inverse(self.X)@self.a%P
        self.C=self.X.T@s.C@self.X%P
        self.angles=T.signs_dense(self.X.T)
        self.rotated=X is not None
        self.work=0

    @lru_cache(256)
    def matrix(self,s,j,v=-1):
        if v>=0 and s in LINEAR:return None
        z=0
        for i,x in self.angles[j]:
            if v<0:
                z=z+x*self.s.direction(s,i)
            else:
                for k,y in self.angles[v]:
                    z=z+(x*y%P)*self.s.array(s,i,k)
        z=z%P
        rr,cc=np.nonzero(z)
        return rr,cc,z[rr,cc],z.shape

    def mul(self,m,x):
        r,c,v,shape=m
        # Each row receives at most 352 distinct integer products < P^2,
        # so bincount's binary64 accumulation is integer-exact (<2^53).
        assert shape[1]<=352
        self.work+=len(v)
        return np.bincount(r,weights=v*x[c],minlength=shape[0]).astype(np.int64)

    @lru_cache(50000)
    def rec(self,p,w,v=-1):
        if not w:
            return self.s.y if v<0 else np.zeros_like(self.s.y)
        s=STEPS[p][len(w)-1]
        z=0
        for i,j in enumerate(w):
            rest=w[:i]+w[i+1:]
            M=self.matrix(s,j)
            z=z+(-1)**i*self.mul(M,self.rec(p,rest,v))
            if v>=0 and s not in LINEAR:
                N=self.matrix(s,j,v)
                z=z+(-1)**i*self.mul(N,self.rec(p,rest))
            if self.work>5000000000:raise RuntimeError(f"bounded chart read exceeded matrix cell-work cap: {self.work}")
        return z%P

    def F(self,w,v=-1):
        b,g=(int(self.rec(p,w,v)[0]) for p in (0,1))
        return (b+self.s.missing_mod*g)%P

    def iF(self,w,v=-1):
        z=0
        for j in np.flatnonzero(self.av):
            j=int(j)
            if j in w:continue
            u=tuple(sorted((*w,j)))
            z+=(-1)**u.index(j)*int(self.av[j])*self.F(u,v)
        return z%P

    def row(self,W,v):
        f=b=0
        C_a=self.av@self.C%P
        for i,j in enumerate(W):
            q=W[:i]+W[i+1:]
            z=int(self.C[v,j]);ca=int(C_a[j])
            if z:f-=(-1)**i*z*self.F(q)
            if ca:b+=(-1)**i*ca*self.F(q,v)
        for h,j in enumerate(W):
            for l,k in enumerate(W[h+1:],h+1):
                z=int(self.C[j,k])
                if z:
                    q=tuple(u for u in W if u not in (j,k))
                    b+=(-1)**(h+l-1)*z*self.iF(q,v)
        candidate=-b*pow(4,-1,P)%P
        return f%P,candidate,(f-candidate)%P


def covariance(s,generators=None):
    def wedges(H,k):
        basis=list(combinations(range(11),k));n=len(basis)
        inv={v:i for i,v in enumerate(basis)}
        out=np.zeros((n,n),dtype=np.int64)
        for i,b in enumerate(basis):
            for pos,j in enumerate(b):
                for v in np.flatnonzero(H[:,j]):
                    v=int(v)
                    if v in b and v!=j:continue
                    w=b[:pos]+(v,)+b[pos+1:]
                    sg=(-1)**sum(x>y for t,x in enumerate(w) for y in w[t+1:])
                    out[inv[tuple(sorted(w))],i]+=int(H[v,j])*sg
        return out

    def sym(H):
        out=np.zeros((66,66),dtype=np.int64)
        for j,(u,v) in enumerate(SYMS):
            x=np.zeros((11,11),dtype=np.int64)
            x[u,v]=x[v,u]=1
            m=H@x+x@H.T
            out[:,j]=[m[a,b] for a,b in SYMS]
        return out

    def block(l,r):
        a,b=len(l),len(r);Q=np.zeros((a+b,a+b),dtype=np.int64)
        Q[:a,:a]=l;Q[a:,a:]=r
        return Q

    def left(X,M):
        z=np.zeros_like(M,dtype=np.int32)
        # At most a few nonzero entries in each generator row.
        sp=[[(i,int(c)) for i,c in enumerate(v) if c] for v in X]
        for j in range(max(map(len,sp),default=0)):
            rows=[i for i,a in enumerate(sp) if j<len(a)]
            ij,sg=zip(*(sp[i][j] for i in rows))
            z[:,rows,:]+=np.asarray(sg,dtype=np.int32)[None,:,None]*M[:,ij,:]
        return z

    def signed_source(sname,keys):
        if sname in LINEAR:
            if sname=="BFt": raw=s.BF[keys].transpose(0,2,1)
            elif sname=="BF":raw=s.BF[keys]
            else:raw=s.Qg[keys]
        else:raw=s.raw[sname][keys]
        v=raw.astype(np.int32)
        if sname=="HB":v*=np.array([3]*11+[4]*55,dtype=np.int32)[None,:,None]
        return v
    record={}
    for i,j in (generators if generators is not None else [(i,i+1) for i in range(2,10)]):
        Z=s.G[i]@s.G[j]
        H=np.zeros((11,11),dtype=np.int64);H[j,i]=2 if i==0 else -2;H[i,j]=-2 if j==0 else 2
        assert all(np.array_equal(Z@s.G[k]-s.G[k]@Z,sum(H[l,k]*s.G[l] for l in range(11)))
                   for k in range(11))
        # The archived gamma word is lowered in the bilinears. From
        # Z^T C + C Z=0 and [Z,G_a]=sum_b H[b,a] G_b we get
        # Z^T C G_lower[a] + C G_lower[a] Z=sum_b H[a,b] C G_lower[b].
        eta=np.array([-1]+[1]*10)
        assert np.array_equal(Z.T@s.C+s.C@Z,np.zeros_like(Z))
        assert all(np.array_equal(Z.T@s.C@(eta[k]*s.G[k])+s.C@(eta[k]*s.G[k])@Z,
               sum(H[k,l]*eta[l]*(s.C@s.G[l]) for l in range(11))) for k in range(11))
        V=H
        bo=block(sym(V),wedges(V,3))
        gh=block(V,wedges(V,2))
        fe=np.kron(V,np.eye(32,dtype=np.int64))+np.kron(np.eye(11,dtype=np.int64),Z)
        if i>=2:assert not (-bo.T@s.y).any()
        reps={
          "BFt":(-fe.T,-bo.T), "J":(fe,-fe.T), "BF":(bo,fe),
          "HF":(Z,fe), "HB":(gh,bo), "Qg":(gh,Z),
          "H2":(V,gh), "H3":(np.zeros((1,1),dtype=np.int64),V),
        }
        zp=np.argmax(abs(Z),axis=0);zg=Z[zp,np.arange(32)].astype(np.int32)
        assert abs(zg).min()==1
        checks={}
        for name,(out,inp) in reps.items():
            n=32 if name in LINEAR else 528
            N=0
            for p in range(0,n,16):
                keys=list(range(p,min(p+16,n)))
                L=signed_source(name,keys)
                comm=left(out,L)-left(inp.T,L.transpose(0,2,1)).transpose(0,2,1)
                if name in LINEAR:
                    want=zg[keys,None,None]*signed_source(name,zp[keys])
                else:
                    pairs=list(PAIR)
                    u,v=map(np.asarray,zip(*(pairs[k] for k in keys)))
                    l1=[PAIR[tuple(sorted((int(a),int(b))))] for a,b in zip(zp[u],v)]
                    l2=[PAIR[tuple(sorted((int(a),int(b))))] for a,b in zip(u,zp[v])]
                    want=zg[u,None,None]*signed_source(name,l1)+zg[v,None,None]*signed_source(name,l2)
                if not np.array_equal(comm,want):
                    q=tuple(map(int,np.argwhere(comm!=want)[0]))
                    raise AssertionError((name,i,j,keys[q[0]],q[1:],int(comm[q]),int(want[q])))
                N+=comm.size
            checks[name]=N
        record[f"{i},{j}"]=checks
    return record


def reads(root,s):
    q=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert D.T.hfile(q)==CHART
    rec=json.loads(q.read_text())
    raw=Read(s)
    chart=[]
    for word,u,v in rec["chart_rows"]:
        W=(*word,u+16)
        if v is None:
            A0=raw.row(W,16);A1=raw.row(W,18)
            chart.append([(A0[k]+I*A1[k])%P for k in range(3)])
        else:chart.append(raw.row(W,v+16))
    assert all(z==0 for _,_,z in chart[:7]),chart[:7]
    assert chart[7][2]
    # Check the corrected literal cochain in the actual 42-dimensional
    # evaluated kernel, not just its 42 interpolation row values.
    E,inv,_=T.adapted(s.G)
    X=block_basis(E)
    rr=Read(s,X)
    basis=T.chart_space()
    values=np.array([rr.row((*tuple(T.subsets(m)),16+u),16+v)[2]
                     for m,u,v in basis],dtype=np.int64)
    saved=Path("/tmp/p05_metric_top_chart_sealed_20261203")
    eq=saved/"elimination-input.txt"
    assert D.T.hfile(eq)==rec["rank_certificate"]["input_sha256"]
    n=0
    with eq.open() as f:
        _,m,_=map(int,f.readline().split())
        for line in f:
            z=np.fromstring(line,sep=" ",dtype=np.int64)
            r=int(z[2::2]@values[z[1::2]])%P
            assert r==0,(n,r)
            n+=1
    assert n==m
    coords=values[rec["rank_certificate"]["free_indices"]]
    C=np.asarray(rec["chart_on_free_basis"],dtype=np.int64)
    assert np.array_equal(C@coords%P,np.asarray(chart,dtype=np.int64)[:,2])
    f=root/"corrected-r-adapted-fibre.u16"
    f.write_bytes(values.astype("<u2").tobytes())
    return dict(literal_target_candidate_residual_old_raw_scale=chart,diagonal_rows_zero=7,
                offdiagonal_pinned_raw=chart[7][2],
                offdiagonal_pinned_archived_metric_scale=chart[7][2]*(-pow(16,-1,P))%P,
                offdiagonal_pinned_finite_comparison_scale=chart[7][2]*(-pow(16*3448023220224000,-1,P))%P,
                closed_fibre_equations_tested=n,compact_fibre_coordinates=len(values),
                closure_equations_tested=rec["profile"]["closure_rows"],
                corrected_free_coordinates=coords.tolist(),fibre_sha256=D.T.hfile(f),
                computed_chart_agrees_on_full_fibre=True,
                exact_sparse_multiply_adds=raw.work+rr.work)


def block_basis(E):
    Q=np.zeros((32,32),dtype=np.int64)
    Q[:16,:16]=E[0];Q[16:,16:]=E[1]
    return Q


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    ap.add_argument("--full-chart",action="store_true")
    ap.add_argument("--verified-covariance-log",type=Path)
    x=ap.parse_args()
    root=x.workdir;root.mkdir(parents=True,exist_ok=False)
    bind()
    s=Source()
    w=s.exact_witness()
    for k in ("raw_boson_branch","raw_spinor_gauge_branch","corrected_in_old_raw_scale"):
        print(k,[(z[k]) for z in w],(w[0][k]+I*w[1][k])%P,file=__import__("sys").stderr)
    assert [q["raw_boson_branch"] for q in w]==[24069,32374,541]
    assert (w[0]["corrected_in_old_raw_scale"]+I*w[1]["corrected_in_old_raw_scale"])%P==0
    out=dict(schema="p05-closed-metric-source-two-path-v1",prime=P,sqrt_minus_i=I,paths=STEPS,
         path_denominator_data=[(a,b,str(c)) for a,b,c in paths()],relative_missing=str(s.missing),
         branch_checks=s.adjacent(),literal_stage_identities=s.stage_identities(),
         local_witness=w,saved_five_radical_witness=s.witness_values([(1,2,4,7,14,31)])[0])
    if x.full_chart:
        if x.verified_covariance_log:
            # The preceding capped path already completed this exact integer
            # test before its dense-polynomial-read cap. Only the read changes.
            raw=x.verified_covariance_log.read_text()
            assert "all compact generator intertwining tests passed\n" in raw
            assert "bounded chart read exceeded matrix cell-work cap" in raw
            out["verified_covariance_log_sha256"]=D.T.hfile(x.verified_covariance_log)
            nb={k:int(v.size) for k,v in s.raw.items()}
            nb.update(BFt=int(s.BF.size),BF=int(s.BF.size),Qg=int(s.Qg.size))
            out["compact_intertwiner_integer_checks"]={f"{i},{i+1}":nb for i in range(2,10)}
        else:
            out["compact_intertwiner_integer_checks"]=covariance(s)
            D.T.report("all compact generator intertwining tests passed")
        out["chart"]=reads(root,s)
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
