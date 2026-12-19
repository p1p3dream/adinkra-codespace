#!/usr/bin/env python3
"""One genuine Weyl-curvature B8 pair on the rank-41 frontier."""
from argparse import ArgumentParser
from itertools import combinations,combinations_with_replacement
from collections import Counter
from pathlib import Path
from time import monotonic
import json
import subprocess

import numpy as np

import p05_full32_metric_b8_two_form_pilot as T2
from p05_full32_metric_b8_scalar_seal import digest,determinant
from p05_full32_metric_b8_traceless_shapovalov import unpack

B,W,P,CAP=T2.B,T2.W,T2.P,T2.CAP


def inventory():
    v=Counter(B.VK);s=Counter(B.W.SIGNS)
    w2=[tuple(x+y for x,y in zip(a,b)) for a,b in combinations(B.VK,2)]
    g3=B.W.subtract(B.W.symmetric(B.W.SIGNS,3),B.W.tensor(v,s))
    R=B.W.tensor(g3,s)
    w4=Counter(tuple(map(sum,zip(*t))) for t in combinations(B.VK,4))
    w=B.W.subtract(B.W.subtract(B.W.symmetric(w2,2),w4),B.W.symmetric(B.VK,2))
    assert sum(w.values())==1144
    rhs=B.W.tensor(R,w)
    ir=np.zeros((9,)*5,dtype=np.int64)
    for h,c in rhs.items():ir[tuple((t+8)//2 for t in h)]=c
    ex=B.W.exterior(B.W.SIGNS,8)
    out=[]
    for h in combinations_with_replacement(range(4,-1,-1),5):
        n=B.W.mult(ir,h); m=B.W.mult(ex,h)
        if n*m:out.append(dict(highest_weight=h,right_multiplicity=n,left_multiplicity=m,pairings=m*n))
    assert sum(t["pairings"] for t in out)==483
    return out


class WeylFrame(T2.TwoFrame):
    def __init__(self):
        super().__init__()
        g=self.geo
        Y=g["Y"];Yi=B.T.inverse(Y)
        ii=g["V2"];ij=g["w2n"];iw=g["vweights"];id0=g["vd"]
        basevec=self.vec_terms
        tt=list(combinations_with_replacement(range(55),2))
        ti={q:i for i,q in enumerate(tt)}
        def symterm(x,y):return ti[tuple(sorted((x,y)))]
        acts={}
        for r,L in basevec.items():
            a=[]
            for i,j in tt:
                t={}
                for k,c in L[i].items(): B.push(t,symterm(k,j),c)
                for k,c in L[j].items(): B.push(t,symterm(i,k),c)
                a.append(t)
            acts[r]=a
        w2=[]
        for a,b in ii:
            (x,u),(y,v)=g["weyl_vector"][a],g["weyl_vector"][b]
            w2.append((ij[tuple(sorted((x,y)))],u*v*(-1 if x>y else 1)%P))
        vd=[]
        for i,j in tt:
            aa,c=id0[i];bb,d=id0[j]
            vd.append((symterm(aa,bb),c*d*pow(1 if i==j else 2,-1,P)%P))
        gv=g["gv"]
        constraints=[]
        for i,j in tt:
            out={}
            a,b=ii[i];c,d=ii[j]
            ids=a,b,c,d
            if len(set(ids))==4:
                parity=(-1)**sum(u>v for u,v in combinations(ids,2))
                B.push(out,(6,*sorted(ids)),parity)
            for (a,b),(c,d) in [(ii[i],ii[j])]+([(ii[j],ii[i])] if i!=j else []):
                k0=1 if i==j else pow(2,-1,P)
                for u,v,s1 in ((a,b,1),(b,a,-1)):
                    for x,y,s2 in ((c,d,1),(d,c,-1)):
                        B.push(out,(7,v,y),k0*s1*s2*int(gv[u,x]))
            constraints.append(out)

        # Derive the longitudinal/transverse split from the actual null
        # plane. Its boost is the pinned Gamma0 Gamma1, not a fitted frame.
        eta=np.diag([-1]+[1]*10).astype(np.int64)
        k=np.array([1,1]+[0]*9,dtype=np.int64)
        ell2=np.array([-1,1]+[0]*9,dtype=np.int64)
        assert k@eta@k==ell2@eta@ell2==0 and k@eta@ell2==2
        PL2=(np.outer(k,ell2)+np.outer(ell2,k))@eta
        assert np.array_equal(PL2,np.diag([2,2]+[0]*9))
        L=eta@PL2//2;T0=eta-L
        K=lambda a,b:np.einsum('ik,jl->ijkl',a,b)-np.einsum('il,jk->ijkl',a,b)
        # Weyl projection of the unit longitudinal curvature, multiplied
        # by 45 so the transverse sectional coefficient is +1.
        R=36*K(L,L)-4*(K(L,T0)+K(T0,L))+K(T0,T0)
        R0=K(L,L)
        Ric=np.einsum('ik,ijkl->jl',eta,R0)
        scal=np.sum(eta*Ric)
        assert np.array_equal(Ric,L) and scal==2
        assert np.array_equal(R,45*R0-5*(K(eta,Ric)+K(Ric,eta))+K(eta,eta))
        assert np.array_equal(R,-R.swapaxes(0,1)) and np.array_equal(R,-R.swapaxes(2,3))
        assert np.array_equal(R,R.transpose(2,3,0,1))
        assert not (R+R.transpose(0,2,3,1)+R.transpose(0,3,1,2)).any()
        assert not np.einsum('ik,ijkl->jl',eta,R).any()
        # Verify every compact rotation and the pinned boost on the raw
        # contravariant polarization, before reducing to the adapted frame.
        rotations=[]
        for a,b in combinations(range(2,11),2):
            X=np.zeros((11,11),dtype=np.int64);X[a,b]=1;X[b,a]=-1
            rotations.append(X)
        X=np.zeros((11,11),dtype=np.int64);X[0,1]=X[1,0]=1;rotations.append(X)
        for X in rotations:
            Q=np.zeros_like(R)
            for j in range(4):
                U=np.moveaxis(R,j,0)
                V=(X@U.reshape(11,-1)).reshape(U.shape)
                Q+=np.moveaxis(V,0,j)
            assert not Q.any()
        G=B.S.Source().G
        spinH=G[0]@G[1]
        # Kernel/source convention: the two null slashes have opposite
        # boosts; their plane induces twice the raw vector boost.
        assert np.array_equal(spinH@(G[0]+G[1])-(G[0]+G[1])@spinH,2*(G[0]+G[1]))
        assert np.array_equal(spinH@(G[1]-G[0])-(G[1]-G[0])@spinH,-2*(G[1]-G[0]))
        raw=np.asarray([[R[i,j,k,l] for k,l in ii] for i,j in ii],dtype=np.int64)
        D=np.asarray([[Yi[i,a]*Yi[j,b]-Yi[i,b]*Yi[j,a] for a,b in ii] for i,j in ii],dtype=np.int64)%P
        pol=(D@raw%P)@D.T%P
        self.polar={t:int(pol[i,j])*(1+(i!=j))%P for t,(i,j) in enumerate(tt) if pol[i,j]}
        assert self.polar
        flat={}
        for t,c in self.polar.items():
            for w,v in constraints[t].items(): B.push(flat,w,c*v)
        assert not flat
        g.update(V2=tt,w2n=ti,vd=vd,vweights=[iw[i]+iw[j] for i,j in tt],weyl_vector=w2)
        assert all(g["vweights"][t]==0 for t in self.polar)
        self.curv_constraints=constraints
        self.vec_terms=acts
        self._racts.cache_clear();self._rduals.cache_clear()
        self.defining=dict(longitudinal_nulls_twice_normalized=[[int(a) for a in k],[int(a) for a in ell2]],
             k_dot_2ell=2,normalized_sector_coefficients=[36,-4,1],
             exact_raw_diagonal_checks=[int(R[0,1,0,1]),int(R[0,2,0,2]),int(R[1,2,1,2]),int(R[2,3,2,3])],
             symmetries_and_Bianchi_full_arrays=True,ricci_zero=True,compact_and_boost_skinny_checks=len(rotations),
             boost_and_polarization_units=self.polar,ambient_pair_quadratics=len(tt),weyl_dimension=1144)

    def trace(self,k):
        f,j=k[:4],k[4]
        for i,l in combinations(range(3),2):
            for mu,g in enumerate(self.F.Qgamma):
                c=int(g[f[i],f[l]])
                if c:yield (5,mu,f[3-i-l],f[-1],j),c
        for k,v in self.curv_constraints[j].items():yield (*k,*f),v


def genuine_join(d):
    base,r=T2.true_join(d)
    base=base[:,:-3] # omit even the trace-subtracted family controls
    scalar=d/"p05_full32_metric_b8_scalar_block-20261203.json"
    s=json.loads(scalar.read_bytes())["modular_top"]
    ids=[("scalar",''.join(map(str,g["highest_weight"])),t) for g in s["scalar_top_blocks"]
         for t in range(len(g["columns"]))]
    tr=[json.loads((d/f"p05_full32_metric_b8_traceless_{q}-20261203.json").read_bytes())
        for q in ("block","shapovalov","slices","shared")]
    trids={}
    def add(h,a,b):
        m=trids.setdefault(h,{})
        assert (a,b) not in m
        m[a,b]=("symmetric_traceless",h,a,b)
    for q in tr[0]["blocks"]:
        for k in q["proof"]["normalized_projection_pairings"]:add(q["weight"],k["left"],k["right"])
    for z in tr[1]["new_columns"]:add(tr[1]["weight"],z["left"],z["right"])
    for q in tr[2]["blocks"]:
        for z in q["new_columns"]:add(q["weight"],z["left"],z["right"])
    for q in tr[3]["blocks"]:
        for z in q["columns"]:add(q["weight"],z["left"],z["right"])
    ids.extend([x for y in trids.values() for x in y.values()])
    assert len(ids)==base.shape[1]
    fields=[d/f"p05_full32_metric_b8_two_form_{q}-20261203.json" for q in ("pilot","continue","promote")]
    pilot,cont,prom=[json.loads(q.read_bytes()) for q in fields]
    cols=[pilot["full_column"]]; ids.append(("two_form",pilot["type"],*pilot["pair_id"]))
    for q in [cont,prom]:
        for b in q["blocks"]:
            for z in b["columns"]:
                cols.append(z["column"])
                ids.append(("two_form",b["weight"],z["left"],z["right"]))
    assert len(cols)==59 and len(ids)==len(set(ids))
    old=np.column_stack((base,np.asarray(cols,dtype=np.int64).T))
    assert old.shape[1]==len(ids)
    return old,r,prom,ids


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    a=p.parse_args();root=a.workdir;root.mkdir(exist_ok=False)
    start=monotonic();d=B.D.R.DIR
    chart=d/"p05_full32_metric_top_chart-20261203.json"
    old,r,prom,ids=genuine_join(d)
    q=np.asarray(prom["quotient_rows"],dtype=np.int64)
    L=(27739*q[0]+q[1])%P
    assert not (L@old%P).any() and L@r%P==26963 and B.minor(old)["rank"]==41
    F=WeylFrame();W.checks_invariance(F);g=W.LiteralWeyl(F)
    labels=json.loads(chart.read_bytes())["chart_rows"]
    packets,ninv=g.packets(labels,range(42)); targets={k[2] for k in packets}
    iv=inventory()
    h=(4,0,0,0,0)
    info=next(k for k in iv if k["highest_weight"]==h)
    assert info["left_multiplicity"]==info["right_multiplicity"]==1
    plan=T2.FactoredPlan(F,h,targets)
    assert any(k[2] in plan.targets and L[k[0]] for k in packets)
    exe=root/"solve"
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
        "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
    dest=root/"40000";dest.mkdir()
    e,ee=B.highest(F,h,1,False,dest)
    u,rr=B.highest(F,h,1,True,dest)
    rhs,rproof=T2.factored_read_right(F,plan,u[0],packets,CAP)
    col,eproof=W.read_left(F,plan,e[0],packets,rhs,CAP)
    z=np.array(col,dtype=np.int64)
    lz=int(L@z%P)
    # Choose a nonzero literal holdout, preferably outside the L support.
    hold=next((i for i,y in enumerate(col) if y and not L[i]),None)
    if hold is None:hold=next((i for i,y in enumerate(col) if y),None)
    audit=None
    if hold is not None:
        raw=[]
        for i,w,t,q,v,_ in packets:
            if i!=hold:continue
            _,_,M,Mi=g.transport(w)
            raw.append((i,w,w,g.poly(q,Mi),g.exterior_covector(v,Mi),()))
        pp=T2.FactoredPlan(F,h,{x[2] for x in raw},work_cap=CAP-plan.work)
        r0,a0=T2.factored_read_right(F,pp,u[0],raw,CAP-rproof["moves"])
        v0,b0=W.read_left(F,pp,e[0],raw,r0,CAP-eproof["moves"])
        assert v0[hold]==col[hold]!=0
        audit=dict(row=hold,transported=col[hold],raw=v0[hold],outside_L_support=not bool(L[hold]),
                   paths=pp.stats(),right=a0,exterior=b0)
    M=np.column_stack((old,z));top=B.minor(M)
    assert top["rank"]==(42 if lz else 41)
    dt=determinant(M[np.ix_(top["rows"],top["cols"])],P)
    assert dt==top["determinant"]!=0
    ids.append(("weyl","40000",0,0))
    explicit=None
    if top["rank"]==42:
        choices=top["cols"];rr0=top["rows"]
        beta=B.T.inverse(M[np.ix_(rr0,choices)])@r[rr0]%P
        assert np.array_equal(M[:,choices]@beta%P,r)
        explicit=dict(selected_genuine_ids=[ids[i] for i in choices],unit_minor=dt,
                      modular_preimage_coefficients=beta.tolist(),verified_rows=42)
    out=dict(schema="p05-genuine-weyl-B8-one-pilot-v1",type="40000",pair_id=[0,0],
        old_genuine_rank=41,old_genuine_only_column_count=old.shape[1],inventory=iv,
        invariant_polarization=F.defining,abstract_plan=plan.stats(),inverse_packets=ninv,
        highest={"E":ee,"R":rr},right=rproof,exterior=eproof,
        L=L.tolist(),L_r=26963,L_column=lz,full_column=col,holdout=audit,
        joined_minor=top,selected_genuine_id_certificate=explicit,
        genuine_only_full_chart_surjectivity=bool(explicit),elapsed=monotonic()-start,
        scope="Single genuine Weyl B8 pair. Full chart only if verified by the selected genuine-unit minor.")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
