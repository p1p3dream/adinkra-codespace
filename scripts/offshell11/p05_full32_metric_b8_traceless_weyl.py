#!/usr/bin/env python3
"""Transport chart functionals literally to dominant transverse B4 weights."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from math import prod
from pathlib import Path
from time import monotonic
import json
import subprocess
import sys

import numpy as np

import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_scalar_seal import digest
from p05_full32_metric_b8_traceless_shapovalov import Plan,read_highs,unpack
from p05_full32_metric_b8_traceless_slices import archived_proof

P,WW,ROOTS,T=B.P,B.WW,B.ROOTS,B.T
CAP=15_000_000
ENTRY_CAP=2_000_000
PLANES=((3,9),(4,6),(5,7),(8,10))


def dominant(w):
    a,*b=unpack(w)
    return B.ew((a,*sorted(map(abs,b),reverse=True)))


def monomial(M):
    ind=np.argmax(M,axis=0)
    assert np.all(np.count_nonzero(M,axis=0)==1) and len(set(ind))==M.shape[0]
    return tuple((int(i),int(M[i,j])) for j,i in enumerate(ind))


def inverse(a):
    b=[None]*len(a)
    for i,(j,c) in enumerate(a):b[j]=i,pow(c,-1,P)
    return tuple(b)


def compose(a,b):
    return tuple((a[j][0],a[j][1]*c%P) for j,c in b)


class LiteralWeyl:
    def __init__(self,F):
        self.F=F
        self.ops={}
        self.cert={}
        G=B.S.Source().G
        def bind(name,U,images,change):
            assert np.array_equal(U.T@U%P,np.eye(32,dtype=np.int64))
            for i,(j,c) in enumerate(images):
                assert np.array_equal(U@G[i]@U.T%P,c*G[j]%P)
            u=monomial(F.F.Xi@U@F.F.X%P)
            for i,(j,_) in enumerate(u):
                a,*v=unpack(WW[i]); d=(a,*change(v))
                assert B.ew(d)==WW[j]
            self.ops[name]=u
            self.cert[name]=dict(raw_vector_images=images,adapted_spin_map=u)
            # Every vector primitive is a signed transverse permutation, so
            # the fixed compact metric polarization is unchanged literally.
            assert all(i==j and c==1 for i,(j,c) in enumerate(images[:2]))
            assert all(j>=2 for j,c in images[2:])
        for k,(a,b) in enumerate(PLANES):
            im=[(i,-1 if i in (b,2) else 1) for i in range(11)]
            bind(f"f{k}",G[b]@G[2]%P,im,lambda v,k=k:[(-x if i==k else x) for i,x in enumerate(v)])
        for k,((a,b),(c,d)) in enumerate(zip(PLANES,PLANES[1:])):
            U=(G[a]-G[c])@(G[b]-G[d])*pow(2,-1,P)%P
            sw={a:c,c:a,b:d,d:b}
            im=[(sw.get(i,i),1) for i in range(11)]
            def shift(v,k=k):
                L=list(v);L[k],L[k+1]=L[k+1],L[k];return L
            bind(f"s{k}",U,im,shift)

    @lru_cache(None)
    def transport(self,w,alt=False):
        a,*v=unpack(w)
        gs=[]
        for i,z in enumerate(v):
            if z<0:
                gs.append(f"f{i}");v[i]=-z
        for i in range(4):
            for j in reversed(range(i+1,4)):
                if v[j]>v[j-1]:
                    gs.append(f"s{j-1}");v[j],v[j-1]=v[j-1],v[j]
        if alt:
            t=next((i for i in range(3) if v[i]==v[i+1]),None)
            if t is not None:gs.append(f"s{t}")
            elif v[-1]==0:gs.append("f3")
            else:raise ValueError("no alternate little Weyl stabilizer for this weight")
        d=B.ew((a,*v))
        assert d==dominant(w)
        identity=tuple((i,1) for i in range(32))
        sp=identity
        for g in gs:sp=compose(self.ops[g],sp)
        spi=inverse(sp)
        assert compose(sp,spi)==compose(spi,sp)==identity
        assert all(j//16==i//16 for i,(j,c) in enumerate(sp))
        return d,tuple(gs),sp,spi

    @staticmethod
    def poly(v,M):
        out={}
        for k,c in v.items():
            a=[M[i] for i in k]
            z=(*sorted(i for i,_ in a[:3]),a[3][0])
            B.push(out,z,c*prod(d for _,d in a))
        return out

    @staticmethod
    def exterior_covector(v,M):
        # In coefficient coordinates the left read is a covector. The
        # inverse transpose of a monomial matrix has the same permutation
        # and reciprocal column factors.
        M=[(i,pow(c,-1,P)) for i,c in M]
        out={}
        for m,c in v.items():
            v=0
            for j in T.subsets(m):
                i,s=M[j]
                c=c*s*T.sign_insert(v,i)%P
                v|=1<<i
            B.push(out,v,c)
        return out

    def packets(self,labels,rows,alt=False):
        F=self.F
        packets=[]
        checks=0
        for i in rows:
            W,sp=B.decompose_label(labels[i])
            q=defaultdict(dict)
            e=defaultdict(dict)
            for v,c in sp:
                for k,z in F.F.Ra(v).items():B.push(q[sum(WW[j] for j in k)],k,c*z)
            for w,c in F.F.Eadj(W).items():
                B.push(e[sum(WW[j] for j in T.subsets(w))],w,c)
            for w in sorted(q.keys()&e.keys()):
                if not q[w]:continue
                use_alt=alt and (0 in unpack(w)[1:] or len(set(map(abs,unpack(w)[1:])))<4)
                d,gs,M,Mi=self.transport(w,use_alt)
                q0=self.poly(q[w],M)
                e0=self.exterior_covector(e[w],M)
                assert self.poly(q0,Mi)==q[w] and self.exterior_covector(e0,Mi)==e[w]
                assert all(sum(WW[j] for j in k)==d for k in q0)
                assert all(sum(WW[j] for j in T.subsets(m))==d for m in e0)
                packets.append((i,w,d,q0,e0,gs))
                checks+=1
        return packets,checks


def read_right(F,plan,rv,packets,limit):
    # Apply transverse reversal for the contravariant form, after applying
    # the transport to the packet. At the last boost cut, the fixed U is
    # contracted into the literal right word exactly as in the old read.
    by=defaultdict(dict)
    for k,(_,_,w,q,_,_) in enumerate(packets):
        if w not in plan.targets:continue
        out={}
        for s,c in q.items():
            g=[F.geo["weyl_spin"][i] for i in s]
            t=(*sorted(x for x,d in g[:3]),g[3][0])
            B.push(out,t,c*prod(d for x,d in g))
        by[w][k]=out
    needed={n for w in by for n in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    vals=defaultdict(dict)
    moves=peak=cuts=0
    maxcut=(0,0)
    def visit(j,v,held,low):
        nonlocal moves,peak,cuts,maxcut
        w=plan.path[j][0]
        assert (w%32==4)==low
        held+=len(v)
        peak=max(peak,held)
        if held>ENTRY_CAP:raise RuntimeError(("transport right entries cap",plan.H,held,j))
        for k,q in by.get(w,{}).items():
            val=0
            for s,c in q.items():
                t,d=F.F.Rdual(s)
                val+=c*d*v.get(t,0)
            if val%P:vals[k][j]=val%P
        for n in child[j]:
            w1,_,r=plan.path[n]
            rt=-ROOTS[r]
            out={}
            for a,c in v.items():
                s=B.B.sym_act(a,F.spin_terms[rt]) if low else F.act(a,rt)
                moves+=len(s)
                if moves>limit:raise RuntimeError(("transport right work cap",plan.H,moves,n))
                for z,d in s.items():B.push(out,z,c*d)
            if not low and w1%32==4:
                assert r==0
                clip={}
                for t,c in out.items():
                    moves+=1
                    if moves>limit:raise RuntimeError(("transport right boost cut cap",plan.H,moves,n))
                    if min(t[:4])>=16:
                        u,d=F.geo["vd"][t[4]]
                        B.push(clip,t[:4],c*d*F.polar.get(u,0))
                cuts+=1;maxcut=max(maxcut,(len(out),len(clip)))
                out=clip
            if out:visit(n,out,held,w1%32==4)
    assert plan.H[0]>2
    from p05_full32_metric_b8_traceless_shapovalov import projection_form,weyl
    norm=projection_form(F,rv,weyl(F,rv))
    assert norm
    for j in child[-1]:visit(j,rv,0,False)
    ni=pow(norm,-1,P)
    rhs=defaultdict(dict)
    for w,V in by.items():
        basis=plan.nodes[w]
        for k in V:
            a=np.array([vals[k].get(j,0) for j in basis],dtype=np.int64)
            v=plan.Gi[w]@(a*ni%P)%P
            for j,c in zip(basis,v):
                if c:rhs[j][k]=int(c)
    return rhs,dict(moves=moves,peak=peak,paths=len(needed),boost_cuts=cuts,largest_cut=maxcut,full_highest_norm=norm)


def read_left(F,plan,ev,packets,rhs,limit):
    needed=set(rhs)
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    col=[0]*42
    moves=peak=0
    def visit(j,v,held):
        nonlocal moves,peak
        held+=len(v)
        peak=max(peak,held)
        if held>ENTRY_CAP:raise RuntimeError(("transport exterior entries cap",plan.H,held,j))
        for a,c in rhs.get(j,{}).items():
            k,_,_,_,q,_=packets[a]
            col[k]=(col[k]+c*sum(qv*v.get(m,0) for m,qv in q.items()))%P
        for n in child[j]:
            root=F.F.down[plan.path[n][2]]
            out={}
            for m,c in v.items():
                z=B.B.ext_act(m,root)
                moves+=len(z)
                if moves>limit:raise RuntimeError(("transport exterior work cap",plan.H,moves,n))
                for u,d in z.items():B.push(out,u,c*d)
            assert out
            visit(n,out,held)
    for j in child[-1]:visit(j,ev,0)
    return col,dict(moves=moves,peak=peak,paths=len(needed))


def checks_invariance(F):
    # The B4 generators are exactly the compact ones needed after the cut.
    for rt in (*ROOTS[1:],*(-z for z in ROOTS[1:])):
        vs=F.geo["vweights"]
        assert all(WW[i]%32==WW[j]%32 for j,L in enumerate(F.spin_terms[rt]) for i,c in L)
        assert all(vs[i]%32==vs[j]%32 for j,L in enumerate(F.vec_terms[rt]) for i in L)
        wav={}
        for j,c in F.polar.items():
            for i,d in F.vec_terms[rt][j].items():B.push(wav,i,c*d)
        assert not wav
    vv={}
    for j,c in F.polar.items():
        a,b=F.geo["V2"][j]
        (x,u),(y,v)=F.geo["weyl_vector"][a],F.geo["weyl_vector"][b]
        B.push(vv,F.geo["w2n"][tuple(sorted((x,y)))],c*u*v)
    assert vv==F.polar


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    p.add_argument("--archives",type=Path,nargs="+",required=True)
    p.add_argument("--weights",nargs="*",default=[])
    p.add_argument("--prefix",type=Path)
    p.add_argument("--preflight",action="store_true")
    x=p.parse_args()
    start=monotonic()
    root=x.workdir;root.mkdir(exist_ok=False)
    d=B.D.R.DIR
    files=[d/f"p05_full32_metric_b8_traceless_{a}-20261203.json" for a in ("block","shapovalov","slices")]
    files += [d/"p05_full32_metric_b8_scalar_block-20261203.json",d/"p05_full32_metric_top_chart-20261203.json"]
    base,cont,slices,scalar,chart=[json.loads(f.read_bytes()) for f in files]
    I={''.join(map(str,a["highest_weight"])):a for a in base["inventory"]}
    columns={}
    olds={}
    def record(w,i,j,c):
        a=columns.setdefault(w,{})
        assert (i,j) not in a
        a[i,j]=c
    for b in base["blocks"]:
        w=b["weight"];olds[w]=b
        for c,z in zip(b["columns"],b["proof"]["normalized_projection_pairings"],strict=True):
            record(w,z["left"],z["right"],c)
    for z in cont["new_columns"]:record(cont["weight"],z["left"],z["right"],z["column"])
    for b in slices["blocks"]:
        for z in b["new_columns"]:record(b["weight"],z["left"],z["right"],z["column"])
    assert sum(map(len,columns.values()))==slices["total_columns"]==76
    baseline={w:len(c) for w,c in columns.items()}
    out=dict(schema="p05-traceless-b8-weyl-weight-transport-v1",inputs={f.name:digest(f) for f in files},blocks=[])
    F=B.Frame();checks_invariance(F)
    W=LiteralWeyl(F);labels=chart["chart_rows"]
    def high(w):
        h=I[w]["highest_weight"]
        m=I[w]
        b=next((a/w for a in x.archives if (a/w).is_dir()),None)
        if b is not None:
            pr=archived_proof(b,F,h,m)
            E,R=read_highs(b,h,F,pr)
        else:
            exe=root/"solve"
            if not exe.exists():
                subprocess.run(["clang++","-O3","-std=c++17",str(Path(B.__file__).with_name(
                    "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
            p=root/w;p.mkdir()
            E,e=B.highest(F,h,m["left_multiplicity"],False,p)
            R,r=B.highest(F,h,m["right_multiplicity"],True,p)
            pr={"E":e,"R":r}
        R,norm=B.orthogonal_highs(F,R)
        return E,R,pr,norm
    all_packets,checks=W.packets(labels,range(42))
    tgt={w for _,_,w,_,_,_ in all_packets}
    out.update(transport_generators=W.cert,dominant_weights=[unpack(w) for w in sorted(tgt)],
               original_weights=len({w for _,w,_,_,_,_ in all_packets}),inverse_packets_checked=checks)
    if x.prefix:
        p=json.loads(x.prefix.read_bytes())
        assert p["inputs"]==out["inputs"]
        assert p["dominant_weights"]==json.loads(json.dumps(out["dominant_weights"]))
        out["blocks"]=p["blocks"]
        for b in out["blocks"]:
            for z in b["columns"]:record(b["weight"],z["left"],z["right"],z["column"])
        out["control"]=p["control"]
        out["prefix"]=digest(x.prefix)
    else:
        # Check a few saved entries on 41000, never the full chart.
        w="41000"
        E,R,pr,norm=high(w)
        ref=columns[w][0,0]
        rows=[k for k,c in enumerate(ref) if c][:2]
        assert len(rows)==2
        out["control"]=dict(type=w,rows=rows,archive_values=[ref[k] for k in rows],checks=[])
        for alt in (False,True):
            q,cr=W.packets(labels,rows,alt=alt)
            pl=Plan(F,tuple(I[w]["highest_weight"]),{d for _,_,d,_,_,_ in q})
            r,rwork=read_right(F,pl,R[0],q,CAP)
            v,vwork=read_left(F,pl,E[0],q,r,CAP)
            assert [v[k] for k in rows]==[ref[k] for k in rows],("Weyl literal control",alt,[v[k] for k in rows],[ref[k] for k in rows])
            out["control"]["checks"].append(dict(alternate=alt,results=[v[k] for k in rows],right=rwork,left=vwork,
                packets=[(i,unpack(w),unpack(d),g) for i,w,d,_,_,g in q]))
        assert out["control"]["checks"][0]["packets"]!=out["control"]["checks"][1]["packets"]
    if x.preflight:
        out["preflight"]=[]
        for w,a in I.items():
            if w[0]<"3" or baseline.get(w,0)==a["pairings"]:continue
            z=dict(weight=w)
            try:
                plan=Plan(F,tuple(a["highest_weight"]),tgt)
                z.update(abstract=plan.work,paths=len(plan.path),pairings=a["pairings"],
                         right_copies=a["right_multiplicity"])
            except RuntimeError as exc:
                if "cap" not in str(exc):raise
                z["cap"]=str(exc)
            out["preflight"].append(z)
    def seal():
        cols=[c for v in columns.values() for c in v.values()]
        out.update(ranks=B.rollup(cols,scalar),total_columns=len(cols),elapsed=monotonic()-start)
        (root/"progress.json").write_text(json.dumps(out,indent=2)+"\n")
    for w in x.weights:
        m=I[w]
        assert w[0]>"2"
        expected={(i,j) for j in range(m["right_multiplicity"]) for i in range(m["left_multiplicity"])}
        miss=expected-set(columns.get(w,{}))
        assert miss
        start0=monotonic()
        b=dict(weight=w,columns=[])
        out["blocks"].append(b)
        mr=ml=0
        try:
            pl=Plan(F,tuple(m["highest_weight"]),tgt)
            b["plan"]=pl.stats()
            E,R,a,norm=high(w)
            b["highest"]=a;b["normalization"]=norm
            for j in sorted({j for _,j in miss}):
                r,rw=read_right(F,pl,R[j],all_packets,CAP-mr)
                mr+=rw["moves"]
                for i in sorted(i for i,k in miss if k==j):
                    v,vw=read_left(F,pl,E[i],all_packets,r,CAP-ml)
                    ml+=vw["moves"]
                    record(w,i,j,v)
                    b["columns"].append(dict(left=i,right=j,column=v,right_work=rw,left_work=vw))
                    seal()
        except RuntimeError as exc:
            if "cap" not in str(exc):raise
            b["capped"]=str(exc)
        b.update(right_moves=mr,left_moves=ml,seconds=monotonic()-start0,
                 complete=set(columns.get(w,{}))==expected)
        seal()
        print(w,len(b["columns"]),b.get("capped"),mr,ml,
              [out["ranks"][k]["rank"] for k in ("joint","joint_with_controls","joint_with_controls_and_r")],
              file=sys.stderr,flush=True)
        if out["ranks"]["joint_with_controls"]["rank"]==42:break
    seal()
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
