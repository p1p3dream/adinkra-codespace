#!/usr/bin/env python3
"""Weight-local contravariant basis for the existing P05 traceless B8 maps."""
from collections import defaultdict
from functools import lru_cache
from math import prod

import numpy as np

from p05_full32_metric_b8_traceless_block import (
    B, P, ROOTS, T, WW, ew, minor, projection_form, push, unpack,
    weight_multiplicity,
)


def weyl(F, v):
    geo=F.geo
    out={}
    for k,c in v.items():
        r=[geo["weyl_spin"][j] for j in k[:4]]
        x,y=[geo["weyl_vector"][j] for j in geo["V2"][k[4]]]
        u=(*sorted(a for a,b in r[:3]),r[3][0],geo["w2n"][tuple(sorted((x[0],y[0])))])
        push(out,u,c*x[1]*y[1]*prod(b for a,b in r))
    return out


def bind(F):
    f=F.F
    q=f.Q
    qi=T.inverse(q)
    u=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(F.geo["weyl_spin"]):u[i,j]=c
    assert np.array_equal(u@u%P,np.eye(32,dtype=np.int64))
    assert np.array_equal(u.T@q@u%P,q)
    ratios=[]; coroot=[]
    for i,r in enumerate(ROOTS):
        e=f.roots[r]; d=f.roots[-r]
        dstar=u@qi@d.T%P@q@u%P
        k=tuple(np.argwhere(e)[0])
        c=int(dstar[k])*pow(int(e[k]),-1,P)%P
        assert c and np.array_equal(dstar,c*e%P)
        h=(e@d-d@e)%P
        hv=np.array([unpack(w)[-1] if i==4 else
                      FractionMod(unpack(w)[i]-unpack(w)[i+1]) for w in WW],dtype=np.int64)
        a=int(np.flatnonzero(hv)[0])
        b=int(h[a,a])*pow(int(hv[a]),-1,P)%P
        assert b and np.array_equal(h,np.diag(hv*b%P))
        for j,s in enumerate(ROOTS):
            if i!=j:
                other=f.roots[-s]
                assert not ((e@other-other@e)%P).any()
        ratios.append(c);coroot.append(b)
    return ratios,coroot


def FractionMod(n):
    return n*pow(2,-1,P)%P


class Plan:
    def __init__(self,F,H,targets,work_cap=15_000_000):
        self.F=F
        self.H=H
        self.targets={w for w in targets if weight_multiplicity(H,w)}
        sizes={w:weight_multiplicity(H,w) for w in self.targets}
        rs,ts=self.root_norm=bind(F)
        self.G={};self.Gi={};self.path=[];self.nodes={};self.work=0
        self.largest_gram=1;self.max_module_weight_dim=1
        up={};down={}
        stack=list(sizes)
        for w in stack:
            for rt in ROOTS:
                p=w+rt
                n=weight_multiplicity(H,p)
                if n and p not in sizes:sizes[p]=n;stack.append(p)
        self.sizes=sizes
        high=ew(tuple(2*a for a in H))
        if not sizes:return
        def depth(w):
            return sum(sum(unpack(high-w)[:i+1])//2 for i in range(5))
        assert high in sizes
        for w in sorted(sizes,key=lambda w:(depth(w),w)):
            self.max_module_weight_dim=max(self.max_module_weight_dim,sizes[w])
            if w==high:
                self.G[w]=self.Gi[w]=np.ones((1,1),dtype=np.int64)
                self.nodes[w]=[0]
                self.path.append((w,-1,-1))
                continue
            parents=[(j,w+rt) for j,rt in enumerate(ROOTS) if w+rt in sizes]
            slots=[];intervals={}
            for j,p in parents:
                a=len(slots)
                slots.extend((j,k) for k in self.nodes[p])
                intervals[j]=slice(a,len(slots))
            n=len(slots)
            assert n>=sizes[w]>0
            if n>1200:raise RuntimeError(("abstract candidate width cap",H,n))
            self.largest_gram=max(self.largest_gram,n)
            a=np.zeros((n,n),dtype=np.int64)
            candidate_up={}
            for i,p in parents:
                g=np.zeros((sizes[p],n),dtype=np.int64)
                for j,q in parents:
                    z=up.get((i,q)); f=down.get((j,p))
                    if z is not None and f is not None:
                        assert f.shape[1]==z.shape[0]
                        g[:,intervals[j]]=f@z%P
                        self.work+=g.shape[0]*z.shape[0]*z.shape[1]
                    if i==j:
                        u=unpack(q)
                        c=(u[-1] if i==4 else FractionMod(u[i]-u[i+1]))*ts[i]%P
                        g[:,intervals[j]]=(g[:,intervals[j]]+c*np.eye(sizes[p],dtype=np.int64))%P
                candidate_up[i]=g
                a[intervals[i]]=rs[i]*(self.G[p]@g%P)%P
                self.work+=sizes[p]**2*n
            assert np.array_equal(a,a.T),("contravariant Gram",H,unpack(w))
            self.work+=n*n*sizes[w]
            if self.work>work_cap:raise RuntimeError(("abstract Gram work cap",H,self.work,unpack(w)))
            c=minor(a)
            assert c["rank"]==sizes[w],("abstract Gram rank",H,unpack(w),c["rank"],sizes[w])
            piv=c["cols"]
            a0=a[np.ix_(piv,piv)]
            ai=T.inverse(a0)
            ch=ai@a[piv,:]%P
            assert np.array_equal(ch[:,piv],np.eye(sizes[w],dtype=np.int64))
            assert np.array_equal(a[:,piv]@ch%P,a)
            self.G[w]=a0;self.Gi[w]=ai
            self.nodes[w]=list(range(len(self.path),len(self.path)+len(piv)))
            self.path.extend((w,slots[j][1],slots[j][0]) for j in piv)
            for i,p in parents:
                up[i,w]=candidate_up[i][:,piv]
                down[i,w]=ch[:,intervals[i]]
        # Each selected label is the corresponding one-word descent from
        # its certified parent, and every target has the full character width.
        assert all(len(self.nodes[w])==sizes[w] for w in self.targets)

    def read(self,right,vs,limit):
        F=self.F
        queries=defaultdict(dict)
        for v in vs:
            q=defaultdict(dict)
            for k,c in F.arg(v).items():
                w=sum(WW[t] for t in k[:4])+F.geo["vweights"][k[4]]
                if w in self.targets:push(q[w],k,c)
            for w,u in q.items():queries[w][v]=weyl(F,u)
        needed=set(k for w in queries for k in self.nodes[w])
        for j in list(needed):
            while self.path[j][1]>=0:
                j=self.path[j][1]
                needed.add(j)
        children=defaultdict(list)
        for j in sorted(needed):children[self.path[j][1]].append(j)
        vals=defaultdict(dict);move=0;peak=0
        def dfs(j,v,live):
            nonlocal move,peak
            w,_,_=self.path[j]
            live+=len(v)
            if live>2_000_000:raise RuntimeError(("abstract right literal path cap",self.H,live))
            peak=max(peak,live)
            for k,q in queries.get(w,{}).items():
                out=projection_form(F,q,v)
                if out:vals[k][j]=out
            for h in children[j]:
                rt=-ROOTS[self.path[h][2]]
                u={}
                for k,c in v.items():
                    z=F.act(k,rt)
                    move+=len(z)
                    if move>limit:raise RuntimeError(("abstract right literal work cap",self.H,move,h))
                    for n,d in z.items():push(u,n,c*d)
                assert u
                dfs(h,u,live)
        for j in children[-1]:dfs(j,right,0)
        norm=projection_form(F,right,weyl(F,right))
        assert norm
        reciprocal=pow(norm,-1,P)
        rhs={}
        for v in vs:
            z={}
            for w,u in queries.items():
                if v not in u:continue
                basis=self.nodes[w]
                a=np.array([vals[v].get(j,0) for j in basis],dtype=np.int64)
                c=self.Gi[w]@(a*reciprocal%P)%P
                for j,x in zip(basis,c):
                    if x:z[j]=int(x)
            rhs[v]=z
        return rhs,dict(literal_moves=move,peak=peak,needed_paths=len(needed))

    def literal_gram_check(self,right,rhs,limit):
        nonzero={self.path[j][0] for q in rhs.values() for j in q}
        if not nonzero:return None
        w=min(nonzero,key=lambda w:(len(self.nodes[w]),w))
        roots={j for j in self.nodes[w]}
        need=set(roots)
        for j in list(roots):
            while self.path[j][1]>=0:
                j=self.path[j][1];need.add(j)
        child=defaultdict(list)
        for j in sorted(need):child[self.path[j][1]].append(j)
        values={};move=0;held=0
        def visit(j,v,live):
            nonlocal move,held
            live+=len(v)
            if j in roots:
                values[j]=v
                held+=len(v)
            if live+held>2_000_000:raise RuntimeError(("audit literal entry cap",self.H,live+held))
            for k in child[j]:
                out={}
                for n,c in v.items():
                    a=self.F.act(n,-ROOTS[self.path[k][2]])
                    move+=len(a)
                    if move>limit:raise RuntimeError(("audit literal work cap",self.H,move))
                    for m,d in a.items():push(out,m,d*c)
                visit(k,out,live)
        for j in child[-1]:visit(j,right,0)
        values=[values[j] for j in self.nodes[w]]
        flipped=[weyl(self.F,u) for u in values]
        assert held+sum(map(len,flipped))<=2_000_000
        dot=lambda p,q:projection_form(self.F,p,q)
        norm=dot(right,weyl(self.F,right))
        n=np.array([[dot(p,q) for q in flipped] for p in values],dtype=np.int64)
        assert np.array_equal(n,self.G[w]*norm%P)
        return dict(weight=unpack(w),literal_gram=n.tolist(),highest_norm=norm,
                    determinant=minor(n)["determinant"],moves=move)

    def stats(self):
        import hashlib
        import json
        return dict(plan_nodes=len(self.path),scheduled_weights=len(self.G),
                    weight_dimensions=[[unpack(w),len(self.nodes[w])] for w in sorted(self.targets)],
                    selected_word_tree_sha256=hashlib.sha256(json.dumps(self.path).encode()).hexdigest(),
                    roots=self.root_norm,largest_candidate_gram=self.largest_gram,
                    max_module_weight_dim=self.max_module_weight_dim,abstract_gram_work=self.work)


def read_highs(saved,h,F,proof):
    from pathlib import Path
    from itertools import combinations
    from p05_full32_metric_b8_scalar_seal import digest
    w=ew(tuple(2*a for a in h))
    if h[0]==2:
        ee=F.F.E_bywt[w]
    else:
        n=4-h[0]
        lo=defaultdict(list)
        for xs in combinations(B.RAD,n):
            lo[sum(WW[t] for t in xs)].append(sum(1<<t for t in xs))
        ee=[]
        for xs in combinations(B.ACT,8-n):
            z=sum(1<<t for t in xs)
            ee.extend(z|x for x in lo[w-sum(WW[t] for t in xs)])
    ans=[]
    for name,ks in (("E",ee),("R",F.basis(w))):
        a=Path(saved)/f"{name}-highest.in"
        b=a.with_suffix(".out")
        assert digest(a)==proof[name]["input_sha256"]
        assert digest(b)==proof[name]["output_sha256"]
        head,_,*rows=b.read_text().splitlines()
        assert int(head.split()[0])==len(ks)==proof[name]["weight_size"]
        assert len(rows)==proof[name]["highest_multiplicity"]
        out=[]
        for row in rows:
            y=list(map(int,row.split()))[1:]
            assert len(y)==len(ks)
            out.append({k:x for k,x in zip(ks,y) if x})
        ans.append(out)
    return ans


def e_read(F, plan, left, data, rhs, limit):
    candidates=defaultdict(dict)
    for i,(_,vv) in enumerate(data):
        for v,c in vv:
            for j,d in rhs[v].items():push(candidates[j],i,c*d)
    target={j for j,v in candidates.items() if v}
    need=set(target)
    for j in list(need):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];need.add(j)
    child=defaultdict(list)
    for j in sorted(need):child[plan.path[j][1]].append(j)
    reads=[F.F.Eadj(w) for w,_ in data]
    col=[0]*len(data)
    moves=0;peak=0
    def dfs(j,L,live):
        nonlocal moves,peak
        live+=len(L);peak=max(peak,live)
        if live>2_000_000:raise RuntimeError(("abstract E live entries cap",plan.H,live))
        for i,c in candidates.get(j,{}).items():
            q=reads[i]
            col[i]=(col[i]+c*sum(v*q.get(k,0) for k,v in L.items()))%P
        for t in child[j]:
            g=F.F.down[plan.path[t][2]]
            r={}
            for k,c in L.items():
                zz=B.ext_act(k,g)
                moves+=len(zz)
                if moves>limit:raise RuntimeError(("abstract E literal work cap",plan.H,moves,t))
                for n,d in zz.items():push(r,n,d*c)
            assert r
            dfs(t,r,live)
    for j in child[-1]:dfs(j,left,0)
    return col,dict(literal_moves=moves,peak=peak,needed_paths=len(need))


def main():
    from argparse import ArgumentParser
    from pathlib import Path
    import json
    from time import monotonic
    from p05_full32_metric_b8_scalar_seal import digest
    from p05_full32_metric_b8_traceless_block import (
        D,Frame,decompose_label,orthogonal_highs,rollup,
    )
    a=ArgumentParser(description=__doc__)
    a.add_argument("--base",type=Path,required=True)
    a.add_argument("--highest",type=Path,required=True)
    a.add_argument("--weight",required=True)
    a.add_argument("--left",nargs="+",type=int,required=True)
    a.add_argument("--right",nargs="+",type=int,required=True)
    a.add_argument("--prefix",type=Path)
    a.add_argument("--audit-first-nonzero",action="store_true")
    a.add_argument("--checkpoint",type=Path,required=True)
    x=a.parse_args()
    t=monotonic()
    base=json.loads(x.base.read_bytes())
    scalar=D.R.DIR/"p05_full32_metric_b8_scalar_block-20261203.json"
    chart=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert base["scalar_sha256"]==digest(scalar) and base["chart_sha256"]==digest(chart)
    scalar_data=json.loads(scalar.read_bytes())
    older=next(b for b in base["blocks"] if b["weight"]==x.weight)
    base_ids={(p["left"],p["right"]) for p in older["proof"]["normalized_projection_pairings"]}
    out=dict(schema="p05-symmetric-traceless-one-word-continuation-v1",
             bound_base_sha256=digest(x.base),scalar_sha256=digest(scalar),chart_sha256=digest(chart),
             weight=x.weight,old_pair_ids=sorted(base_ids),new_columns=[],complete=False)
    prior_r=prior_e=0
    if x.prefix:
        p=json.loads(x.prefix.read_bytes())
        assert p["bound_base_sha256"]==out["bound_base_sha256"] and p["weight"]==x.weight
        out["new_columns"]=p["new_columns"]
        out["continuation_prefix_sha256"]=digest(x.prefix)
        prior_r=p.get("total_right_moves",p["new_right_moves_this_run"])
        prior_e=p.get("total_exterior_moves",p["new_exterior_moves_this_run"])
    seen=base_ids|{(c["left"],c["right"]) for c in out["new_columns"]}
    assert not any((i,j) in seen for i in x.left for j in x.right)
    h=tuple(map(int,x.weight))
    f=Frame()
    ee,rr=read_highs(x.highest,h,f,older["proof"])
    rr,change=orthogonal_highs(f,rr)
    assert change==older["proof"]["R_copy_normalization"]
    out["right_copy_normalization"]=change
    assert all(0<=i<len(ee) for i in x.left) and all(0<=i<len(rr) for i in x.right)
    labels=json.loads(chart.read_bytes())["chart_rows"]
    data=list(map(decompose_label,labels))
    vs={v for _,w in data for v,_ in w}
    ws={sum(WW[t] for t in k[:4])+f.geo["vweights"][k[4]] for v in vs for k in f.arg(v)}
    plan=Plan(f,h,ws)
    out["plan"]=plan.stats()
    out["plan_seconds"]=monotonic()-t
    extra_r=0
    extra_e=0
    cap=15_000_000
    old_cols=[c for b in base["blocks"] for c in b["columns"]]
    def save():
        out["elapsed"]=monotonic()-t
        out["new_right_moves_this_run"]=extra_r
        out["new_exterior_moves_this_run"]=extra_e
        out["total_right_moves"]=prior_r+extra_r
        out["total_exterior_moves"]=prior_e+extra_e
        out["union_ranks"]=rollup(old_cols+[z["column"] for z in out["new_columns"]],scalar_data)
        x.checkpoint.write_text(json.dumps(out,indent=2)+"\n")
    for r in x.right:
        try:
            ts=monotonic()
            rhs,rproof=plan.read(rr[r],vs,cap-prior_r-extra_r)
            extra_r+=rproof["literal_moves"]
            rproof["seconds"]=monotonic()-ts
            if x.audit_first_nonzero and "literal_gram_audit" not in out:
                audit=plan.literal_gram_check(rr[r],rhs,cap-prior_r-extra_r)
                if audit:
                    audit["right"]=r
                    extra_r+=audit["moves"]
                    out["literal_gram_audit"]=audit
            for l in x.left:
                ts=monotonic()
                col,eproof=e_read(f,plan,ee[l],data,rhs,cap-prior_e-extra_e)
                eproof["seconds"]=monotonic()-ts
                extra_e+=eproof["literal_moves"]
                out["new_columns"].append(dict(left=l,right=r,column=col,R=rproof,E=eproof))
                save()
        except RuntimeError as exc:
            if "cap" not in str(exc):raise
            out["capped"]=str(exc)
            break
    out["complete"]=len(base_ids)+len(out["new_columns"])==len(ee)*len(rr)
    save()
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
