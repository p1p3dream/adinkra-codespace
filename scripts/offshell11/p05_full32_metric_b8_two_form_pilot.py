#!/usr/bin/env python3
"""One genuine bivector B8 highest pairing and a raw holdout."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from math import prod
from pathlib import Path
from time import monotonic
import json
import subprocess

import numpy as np

import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_traceless_factor import W,FactoredPlan,factored_read_right
import p05_full32_metric_b8_traceless_shapovalov as Sh
from p05_full32_metric_b8_scalar_seal import determinant,digest

P=B.P
CAP=15_000_000


def inventory():
    s=Counter(B.W.SIGNS)
    v=Counter(B.VK)
    L=Counter(tuple(x+y for x,y in zip(a,b)) for a,b in combinations(B.VK,2))
    g3=B.W.subtract(B.W.symmetric(B.W.SIGNS,3),B.W.tensor(v,s))
    r=B.W.tensor(B.W.tensor(g3,s),L)
    a=np.zeros((9,)*5,dtype=np.int64)
    for w,n in r.items():a[tuple((z+8)//2 for z in w)]=n
    ex=B.W.exterior(B.W.SIGNS,8)
    out=[]
    for h in combinations_with_replacement(range(4,-1,-1),5):
        m=B.W.mult(a,h);l=B.W.mult(ex,h)
        if m*l:
            d=tuple(2*x for x in h)
            out.append(dict(highest_weight=h,left_multiplicity=l,right_multiplicity=m,
                            pairings=l*m,exterior_slice=B.W.coefficient(ex,d),
                            right_slice_after_pure_spinor_trace=B.W.coefficient(a,d)))
    assert sum(q["pairings"] for q in out)==153
    return out


class TwoFrame(B.Frame):
    def __init__(self):
        super().__init__()
        g=self.geo
        Y=g["Y"]
        Yi=B.T.inverse(Y)
        G=B.S.Source().G
        adapted=np.einsum('mu,mab->uab',Y,G)%P
        assert np.array_equal(Yi@Y%P,np.eye(11,dtype=np.int64))
        ii=list(combinations(range(11),2))
        keys={w:j for j,w in enumerate(ii)}
        vweights=[B.ew(tuple(x+y for x,y in zip(B.VK[i],B.VK[j]))) for i,j in ii]
        pair=np.asarray([(adapted[i]@adapted[j]-adapted[j]@adapted[i])*pow(2,-1,P)%P for i,j in ii])
        raw=np.asarray([G[i]@G[j] for i,j in ii]).reshape(55,-1)
        assert np.array_equal(raw@raw.T,32*np.eye(55,dtype=np.int64))
        acts={}
        action_checks=0
        for r,L in g["vector_root"].items():
            a=[]
            for i,j in ii:
                out={}
                def put(x,y,z):
                    if x!=y:B.push(out,keys[tuple(sorted((x,y)))],z*(-1 if x>y else 1))
                for k,c in L[i]:put(k,j,c)
                for k,c in L[j]:put(i,k,c)
                a.append(out)
            lift=self.F.X@self.F.roots[r]@self.F.Xi%P
            for j,out in enumerate(a):
                got=np.zeros_like(lift)
                for k,c in out.items():got=(got+c*pair[k])%P
                assert np.array_equal(got,(lift@pair[j]-pair[j]@lift)%P)
                action_checks+=1
            acts[r]=a
        cv=Y.T@Y%P
        assert np.all(np.count_nonzero(cv,axis=0)==1)
        vp=np.argmax(cv,axis=0)
        vd=[]
        for i,j in ii:
            a,b=int(vp[i]),int(vp[j])
            vd.append((keys[tuple(sorted((a,b)))],int(cv[a,i])*int(cv[b,j])*(-1 if a>b else 1)%P))
        rawpol=np.zeros((11,11),dtype=np.int64)
        rawpol[0,1]=1;rawpol[1,0]=-1
        pol=Yi@rawpol@Yi.T%P
        g.update(V2=ii,w2n=keys,vd=vd,vweights=vweights)
        self.vec_terms=acts
        self.polar={i:int(pol[u,v]) for i,(u,v) in enumerate(ii) if pol[u,v]}
        assert len(self.polar)==1 and all(vweights[w]==0 for w in self.polar)
        check=np.zeros_like(adapted[0])
        for i,c in self.polar.items():check=(check+c*pair[i])%P
        assert np.array_equal(check,G[0]@G[1]%P)
        self._racts.cache_clear();self._rduals.cache_clear()
        self.defining=dict(spin_pair_action_checks=action_checks,raw_clifford_pair_gram_rank=55,
                           raw_polarization=[0,1],adapted_polarization=self.polar,
                           physical_clifford_polarization="Gamma0 Gamma1")

    def trace(self,k):
        f,w=k[:4],k[4]
        for i,j in combinations(range(3),2):
            for mu,mat in enumerate(self.F.Qgamma):
                n=int(mat[f[i],f[j]])
                if n:yield (5,mu,f[3-i-j],f[-1],w),n


def bivector_weyl(F,v):
    g=F.geo
    out={}
    for k,c in v.items():
        r=[g["weyl_spin"][j] for j in k[:4]]
        a,b=[g["weyl_vector"][j] for j in g["V2"][k[4]]]
        inds=(*sorted(i for i,d in r[:3]),r[3][0],g["w2n"][tuple(sorted((a[0],b[0])))])
        B.push(out,inds,c*a[1]*b[1]*prod(d for i,d in r)*(-1 if a[0]>b[0] else 1))
    return out


def true_join(d):
    def load(k):
        return json.loads((d/f"p05_full32_metric_b8_{k}-20261203.json").read_bytes())
    base,wo,sl,sh,sr=map(load,("traceless_block","traceless_shapovalov","traceless_slices","traceless_shared","scalar_block"))
    U={}
    def add(w,i,j,c):
        t=U.setdefault(w,{})
        assert (i,j) not in t
        t[i,j]=c
    for b in base["blocks"]:
        for v,c in zip(b["proof"]["normalized_projection_pairings"],b["columns"],strict=True):
            add(b["weight"],v["left"],v["right"],c)
    for c in wo["new_columns"]:add(wo["weight"],c["left"],c["right"],c["column"])
    for b in sl["blocks"]:
        for c in b["new_columns"]:add(b["weight"],c["left"],c["right"],c["column"])
    for b in sh["blocks"]:
        for c in b["columns"]:add(b["weight"],c["left"],c["right"],c["column"])
    cols=[c for w in U.values() for c in w.values()]
    assert len(cols)==108
    scalar=[c for w in sr["modular_top"]["scalar_top_blocks"] for c in w["columns"]]
    m=np.column_stack((np.array(scalar+cols,dtype=np.int64).T,B.family(sr)))
    return m,np.array(sr["modular_top"]["corrected_r"],dtype=np.int64)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    x=p.parse_args();root=x.workdir;root.mkdir(exist_ok=False)
    start=monotonic()
    d=B.D.R.DIR
    chart=d/"p05_full32_metric_top_chart-20261203.json"
    quot=d/"p05_full32_metric_b8_frontier_quotient-20261203.json"
    data=json.loads(chart.read_bytes())["chart_rows"]
    old,r=true_join(d)
    Qj=json.loads(quot.read_bytes());Q=np.array(Qj["annihilating_rows"],dtype=np.int64)
    assert Q.shape==(4,42) and not (Q@old%P).any()
    assert (Q@r%P).tolist()==Qj["corrected_r_in_quotient"]==[0,31859,11919,41278]
    iv=inventory()
    h=(3,3,1,0,0)
    i=next(a for a in iv if a["highest_weight"]==h)
    assert i["left_multiplicity"]==i["right_multiplicity"]==1
    F=TwoFrame();W.checks_invariance(F);g=W.LiteralWeyl(F)
    Sh.weyl=bivector_weyl
    packets,n_inv=g.packets(data,range(42))
    targets={t[2] for t in packets}
    plan=FactoredPlan(F,h,targets)
    exe=root/"solve"
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
        "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
    folder=root/"33100";folder.mkdir()
    e,left=B.highest(F,h,1,False,folder)
    u,right=B.highest(F,h,1,True,folder)
    rhs,rproof=factored_read_right(F,plan,u[0],packets,CAP)
    col,eproof=W.read_left(F,plan,e[0],packets,rhs,CAP)
    # The holdout is not in the quotient supports. Rebuild just that raw
    # untransported row using the identical global highest vectors.
    used=set(np.flatnonzero(np.any(Q,axis=0)))
    held=next(j for j,v in enumerate(col) if v and j not in used)
    raw=[]
    for row,w,t,pq,pe,_ in packets:
        if row!=held:continue
        d0,gs,M,Mi=g.transport(w)
        raw.append((row,w,w,g.poly(pq,Mi),g.exterior_covector(pe,Mi),()))
    hplan=FactoredPlan(F,h,{t[2] for t in raw},work_cap=CAP-plan.work)
    hr,hp=factored_read_right(F,hplan,u[0],raw,CAP-rproof["moves"])
    hv,ep=W.read_left(F,hplan,e[0],raw,hr,CAP-eproof["moves"])
    assert hv[held]==col[held]!=0
    z=np.array(col,dtype=np.int64)
    q=Q@z%P
    M=np.column_stack((old,z))
    t=B.minor(M)
    aug=B.minor(np.column_stack((M,r)))
    if t['rank']:
        assert determinant(M[np.ix_(t['rows'],t['cols'])],P)==t['determinant']
    if aug['rank']:
        assert determinant(np.column_stack((M,r))[np.ix_(aug['rows'],aug['cols'])],P)==aug['determinant']
    out=dict(schema="p05-genuine-bivector-b8-one-quotient-pilot-v1",type="33100",pair_id=[0,0],
         weight=h,inputs={f.name:digest(f) for f in (chart,quot,d/"p05_full32_metric_b8_traceless_shared-20261203.json")},
         inventory=iv,global_q0_width_not_used_as_top_rank=105,
         defining_map=F.defining,highest={"left":left,"right":right},
         inverse_packets=n_inv,dominant_weight_count=len(targets),plan=plan.stats(),
         right=rproof,exterior=eproof,full_column=col,quotient=q.tolist(),
         holdout=dict(row=held,transported=col[held],raw=hv[held],packets=len(raw),plan=hplan.stats(),right=hp,exterior=ep),
         joined=t,augmented=aug,elapsed=monotonic()-start,
         scope="One genuine global bivector column; characteristic-zero lower bound from any unit minor, not a full-sector calculation.")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
