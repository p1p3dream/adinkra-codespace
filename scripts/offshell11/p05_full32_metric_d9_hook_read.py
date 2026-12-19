#!/usr/bin/env python3
"""Genuine traceless-hook D9 fixed-panel columns and exact joined membership."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
import fcntl
from functools import lru_cache
from itertools import combinations,product
from math import factorial,lcm,prod
from pathlib import Path
from time import monotonic
import json
import subprocess
import tarfile

import numpy as np
import p05_full32_metric_d9_join_collocation as J
import p05_full32_metric_d9_cubic_collocation as L
import p05_full32_metric_d9_cubic_complete as C
import p05_full32_metric_d9_cubic_complete_exact as HC

E,M,X,V,T,S,W,D,B,P,Z=L.E,C.M,C.X,C.V,C.T,C.S,C.W,C.D,C.B,C.P,C.Z
ROOTS=V.ROOTS
HANDOFF="b77c69133b05c41d3bc66a0e728ee95b5ddd70c2c373276af59d97478414976a"
JOINED="29f1f9091342ce0f47231870535ffae170364e657d5aae89f76fa234a932141e"


def hookterm(a,b,c):
    return ((a,b,c),1) if b<c else ((a,c,b),-1 if b>c else 0)


def perm_sign(q):
    if len(set(q))<len(q):return 0
    return (-1)**sum(a>b for i,a in enumerate(q) for b in q[i+1:])


def makepol(k,ell,metric_inverse,sc=lambda v:v):
    """5 k⊗(k∧ell) plus g^{-1} wedged with k in its second leg."""
    v={}
    for i in range(11):
        for j,l in combinations(range(11),2):
            a=k[i]*5*(k[j]*ell[l]-k[l]*ell[j])+metric_inverse[i,j]*k[l]-metric_inverse[i,l]*k[j]
            X.add(v,(i,j,l),sc(a))
    return v


def act_hook(k,A):
    out={};a,b,c=k
    for j,d in A[a]:
        X.add(out,(j,b,c),d)
    for j,d in A[b]:
        q,t=hookterm(a,j,c)
        if t:X.add(out,q,W.sm(t,d))
    for j,d in A[c]:
        q,t=hookterm(a,b,j)
        if t:X.add(out,q,W.sm(t,d))
    return out


def physical_check():
    eta=np.diag([-1]+[1]*10);k=np.array([1,-1]+[0]*9);el=np.array([-1,-1]+[0]*9)
    pol=makepol(k,el,eta,E.integer)
    assert k@eta@k==el@eta@el==0 and k@eta@el==2 and pol
    alt={};trace={}
    for (a,b,c),v in pol.items():
        X.add(alt,tuple(sorted((a,b,c))),W.sm(perm_sign((a,b,c)),v))
        X.add(trace,c,W.sm(int(eta[a,b]),v))
        X.add(trace,b,W.sm(-int(eta[a,c]),v))
    assert not alt and not trace
    def apply(A):
        p={}
        for m,v in pol.items():
            for q,z in act_hook(m,A).items():X.add(p,q,X.mul(v,z))
        return p
    for a,b in combinations(range(2,11),2):
        A=[[] for _ in range(11)];A[a]=[(b,(1,0))];A[b]=[(a,(-1,0))]
        assert not apply(tuple(map(tuple,A)))
    A=[[] for _ in range(11)];A[0]=[(1,(-2,0))];A[1]=[(0,(-2,0))]
    assert apply(tuple(map(tuple,A)))=={q:W.sm(2,v) for q,v in pol.items()}
    return dict(k=k.tolist(),ell=el.tolist(),metric=eta.diagonal().tolist(),
                physical_boost_generator_01=-2,physical_boost_generator_10=-2,
                physical_boost_weight=2,compact_generators=36,wedge_zero=True,
                trace_zero=True,pol=[[m,D.stringify(v)] for m,v in sorted(pol.items())])


class HookExact(E.Frame):
    def __init__(self,f):
        super().__init__(f)
        vv=X.units([0,1,-1,1j,-1j],1)
        Y0=f.geo["Y"]
        Y=np.array([complex(*vv[int(a)]) for a in Y0.ravel()]).reshape(11,11)
        H=Y.T@Y
        assert np.all(np.count_nonzero(H,axis=0)==1)
        Hi=np.zeros_like(H)
        for i in range(11):
            j=int(np.flatnonzero(H[:,i])[0])
            Hi[i,j]=1/H[j,i]
        Yi=Hi@Y.T
        assert np.array_equal(Yi@Y,np.eye(11))
        X.small(Yi,B.T.inverse(Y0),2)
        k=Yi@np.array([1,-1]+[0]*9)
        el=Yi@np.array([-1,-1]+[0]*9)
        eta=np.diag([-1]+[1]*10)
        self.pol=makepol(k,el,Yi@eta@Yi.T,lambda a:E.integer(8*a))
        vecw=f.base.vweights
        assert all(sum(vecw[i] for i in m)==-2 for m in self.pol)
        self.verify_cartan()

    def verify_cartan(self):
        z={}
        for (a,b,c),v in self.pol.items():
            X.add(z,(0,*sorted((a,b,c))),W.sm(perm_sign((a,b,c)),v))
            X.add(z,(1,c),X.mul(E.integer(self.g[a,b]),v))
            X.add(z,(1,b),W.neg(X.mul(E.integer(self.g[a,c]),v)))
        assert not z
        for root in (*ROOTS[1:],*(-q for q in ROOTS[1:])):
            t={}
            for k,v in self.pol.items():
                for q,s in act_hook(k,self.R[root]).items():X.add(t,q,X.mul(v,s))
            assert not t

    @lru_cache(18000)
    def r_act(self,k,r):
        a,b=k[:3],k[3:]
        out={(*t,*b):v for t,v in E.sym(a,self.E[r]).items()}
        for t,c in act_hook(b,self.R[r]).items():X.add(out,(*a,*t),c)
        return out

    @lru_cache(18000)
    def r_trace(self,k):
        a=k[:3];i,j,l=k[3:]
        out={}
        for b,c in combinations(range(3),2):
            for mu,A in enumerate(self.x.QG):
                X.add(out,(5,mu,a[3-b-c],i,j,l),E.integer(A[a[b],a[c]]))
        sign=perm_sign((i,j,l))
        if sign:X.add(out,(6,*a,*sorted((i,j,l))),(sign,0))
        X.add(out,(7,*a,l),E.integer(self.g[i,j]))
        X.add(out,(7,*a,j),W.neg(E.integer(self.g[i,l])))
        return out

    @lru_cache(18000)
    def dual(self,k):
        a,b=k[:3],k[3:]
        rs=[self.x.revS[j] for j in a]
        ds=[self.x.dualS[j] for j,d in rs]
        rv=[self.x.revV[j] for j in b]
        dv=[self.x.dualV[j] for j,d in rv]
        q,sign=hookterm(*(j for j,d in dv))
        assert sign
        z=sign*prod(d for _,d in rs+ds+rv+dv)*prod(factorial(n) for n in Counter(a).values())
        return (*sorted(j for j,d in ds),*q),E.integer(z)


class HookSolver:
    def __init__(self):
        self.sym=M.Frame()
        self.x=HookExact(self.sym)
        self.x.f=self
        self.T=[(i,j,l) for i in range(11) for j,l in combinations(range(11),2)]
        self.wts={m:sum(self.sym.wt[j] for j in m) for m in self.T}

    def __getattr__(self,k):
        return getattr(self.sym,k)

    def basis(self,w):
        return [(*a,*b) for b,v in self.wts.items() for a in self.sym.poly[w-v]]

    def act(self,k,r):
        return {a:X.red(v) for a,v in self.x.r_act(k,r).items()}

    def trace(self,k):
        return {a:X.red(v) for a,v in self.x.r_trace(k).items()}


def right_exact(x,h,root,meta,j):
    keys,r,free=E.read_high(h,root,meta,j,True,x.f)
    eq=defaultdict(dict)
    for i,k in enumerate(keys):
        for n,rt in enumerate(ROOTS):
            for m,c in x.r_act(k,rt).items():X.add(eq[n,m],i,c)
        for m,c in x.r_trace(k).items():X.add(eq[m],i,c)
    edges=defaultdict(list)
    for row in eq.values():
        if not row:continue
        i=next(iter(row));p=int(bool(row[i][1]))
        for l,z in row.items():
            assert not (z[0] and z[1])
            s=p^int(bool(z[1]))
            edges[i].append((l,s));edges[l].append((i,s))
    ph={free:0};todo=[free]
    for i in todo:
        for j,s in edges[i]:
            n=ph[i]^s
            if j in ph:assert ph[j]==n
            else:ph[j]=n;todo.append(j)
    for i,c in enumerate(r):
        if c:assert i in ph
    phase={i:p for i,p in ph.items() if r[i]}
    dec={i:r[i]*pow(B.I,-p,P)%P for i,p in phase.items()}
    values={i:E.E.rr(c) for i,c in dec.items()}
    rows=[]
    for a in eq.values():
        q=[(i,X.mul(c,(0,1) if phase[i] else (1,0))) for i,c in a.items() if i in phase]
        if not q:continue
        s=int(bool(q[0][1][1]))
        assert all(c[1-s]==0 for _,c in q)
        rows.append([(i,c[s]) for i,c in q])
    def check(values):
        return all(not sum(c*values[j] for j,c in a) for a in rows)
    if None not in values.values() and check(values):
        den=lcm(*(b.denominator for b in values.values()))
        numbers={i:int(d*den) for i,d in values.items()}
    else:
        ordered=sorted(rows,key=len,reverse=True)
        hi=ordered[:min(20,len(ordered))]
        def z(i,d):
            return E.E.center(dec[i]*d)
        for den in range(1,4097):
            if not all(not sum(c*z(i,den) for i,c in a) for a in hi):continue
            numbers={i:z(i,den) for i in phase}
            if check(numbers):break
        else:
            raise RuntimeError(("hook right normalized exact lift not found within scale 4096",h,j))
    assert numbers[free]==den and den%P
    v={i:(0,n) if phase[i] else (n,0) for i,n in numbers.items()}
    assert all(T.sumz(X.mul(c,v.get(j,Z)) for j,c in a.items())==Z for a in eq.values())
    return {keys[i]:a for i,a in v.items()},den,len(eq)


def archive_left(root,work):
    source=root/(L.PREFIX+"-input.tgz")
    loc=work/"left-cache";loc.mkdir(exist_ok=True)
    blocks={}
    with tarfile.open(source) as arc:
        for label in ("prior","screen"):
            p=arc.extractfile(label+"/receipt.json").read()
            from hashlib import sha256
            want=C.SCREEN if label=="prior" else "bf41bbf8a37cbff20571d2c85570c0a78f32900ca6d6cfee51f9db97a9de3c48"
            assert sha256(p).hexdigest()==want
            rr=json.loads(p)
            for d in rr["blocks"]:
                if "highest" not in d:continue
                h=tuple(d["weight_doubled" if label=="prior" else "doubled_highest"])
                if h in blocks:continue
                nm="".join(map(str,h))
                path=loc/nm;path.mkdir(exist_ok=True)
                f=path/"E.out"
                if not f.exists():
                    f.write_bytes(arc.extractfile(f"{label}/{nm}/E.out").read())
                assert V.L.digest(f)==d["highest"][0]["output"]
                blocks[h]=path,d["highest"][0]
    return blocks


def reduced_left_from_archive(root,work,f,x):
    from p05_full32_metric_d9_cubic_small_restart import left as reduced_left
    arc=root/(L.PREFIX+"-input.tgz")
    assert V.L.digest(arc)=="8073ad4cd42b55f7d54d1a3fe92981e58c3373517ef82cf3c87ee9dca2b19603"
    q=work/"reused-reduced-left-33111";q.mkdir(exist_ok=True)
    with tarfile.open(arc) as p:
        for name in ("E-compressed.out","receipt.json"):
            dst=q/name
            if not dst.exists():dst.write_bytes(p.extractfile("reduced/"+name).read())
    assert V.L.digest(q/"receipt.json")=="5eee0ea3b60265a8a5dd62c5451bbda9cec7b191cc3bc670997469be0aca9c17"
    prior=L.load(q/"receipt.json")["left_highest"]
    e,ed,cert=reduced_left(f,x,q,prior)
    assert json.loads(json.dumps(cert))==prior
    return e,ed,cert


def archive_hook_prior(root,work):
    name="p05_full32_metric_d9_hook_fixed64-20261203"
    src=root/(name+"-input.tgz");rec=root/(name+".json")
    assert V.L.digest(src)=="ec61d53d5a396c8887761dc193aeb146c4e04a22044d32d93343ca665c82a798"
    assert V.L.digest(rec)=="ff8b66c139eb873e7140f85d52b6b38e03bae1ca44dda99176ad5fed4d90610a"
    r=L.load(rec);out={}
    with tarfile.open(src) as arc:
        for d in r["blocks"]:
            if "right" not in d:continue
            h=tuple(d["highest"]);nm="".join(map(str,h))
            right=work/"prior-hook"/nm;right.mkdir(exist_ok=True,parents=True)
            left=right
            norms=[(right/"R.out",nm+"/R.out",d["right"]["output"])]
            if d["left_reused"]:
                left=work/"prior-hook"/"left-cache"/nm
                left.mkdir(exist_ok=True,parents=True)
            parent=("left-cache/" if d["left_reused"] else "")+nm+"/E.out"
            norms.append((left/"E.out",parent,d["left"]["output"]))
            for file,item,digest in norms:
                if not file.exists():file.write_bytes(arc.extractfile(item).read())
                assert V.L.digest(file)==digest
            out[h]=(left,d["left"],right,d["right"])
    parked={tuple(b["highest"]):b["error"] for b in r["blocked"]
            if "projected raising work cap" in b.get("error","")}
    return out,parked


def base_data():
    root,_,_,words,A,Y,_,_,_=J.getdata()
    base=root/"p05_full32_metric_d9_vector_cubic_collocation-20261203.json"
    inv=root/"p05_full32_metric_d9_vector_cubic_collocation-20261203-hook-inventory.json"
    assert V.L.digest(base)==JOINED and V.L.digest(inv)==HANDOFF
    base=L.load(base);it=L.load(inv)
    for row in base["rows"]:
        assert row["row_id"]==len(A)
        words.append(tuple(row["word"]));A.append(list(map(L.g,row["candidate"])))
        Y.append(L.g(row["source"]))
    assert len(A)==len(Y)==64 and it["literal_stripped_words"]==list(map(list,words))
    assert base["dual"]["terms"]==it["dual_terms"]
    piv=base["pivot_rows"];pc=base["pivot_columns"]
    theta={q["row"]:L.g(q["value"]) for q in base["dual"]["terms"]}
    dot=lambda v:L.dot(list(theta.values()),[v[j] for j in theta])
    assert all(dot(q)==Z for q in zip(*A,strict=True))
    assert dot(Y)==L.g(it["normalized_source_value"])
    return root,words,A,Y,piv,pc,dot,it


def extended_data(path):
    """Bind an exact failed tested-span panel before reading any unread hook."""
    import p05_full32_metric_d9_hook_collocation as K
    r=L.load(path)
    if r["schema"]=="p05-d9-fixed-panel-after80-v1":
        import p05_full32_metric_d9_hook_after80 as N
        root,words,A,Y,x,ids,old,manifest,last=N.data()
        assert r["parent"]==N.PARENT and r["panel_parent"]==N.LAST_PANEL
        pin=path.parent/"candidate.json"
        if not pin.exists():pin=path.with_name(path.stem+"-candidate.json")
        assert V.L.digest(pin)==r["candidate_digest"]
        candidates=L.load(pin)
        records=r["source"];rows=candidates["complete_rows"]
        rank=r["panel_affine"];src="value";ii=r["manifest_indices"]
        assert ii==candidates["indices"]==[v["manifest_index"] for v in records]
        assert len(A[0])==57
    elif r["schema"]=="p05-d9-fixed-panel-after68-v1":
        import p05_full32_metric_d9_hook_next_panel as N
        root,words,A,Y,x,ids,old,manifest,seed=N.data()
        assert r["parent"]==N.PARENT and r["holdout"]==N.HOLDOUT
        records=r["rows"];rows=[v["candidate"] for v in records]
        rank=r["panel_affine"];src="literal_source";ii=list(range(N.START_INDEX,N.START_INDEX+len(records)))
        assert ii==[v["index"] for v in records] and len(A[0])==41
    else:
        root,words,A,Y,x,ids,old,cache,manifest=K.data()
        assert r["parent"]==K.PARENT
        records=r["rows"];rows=r["span_rows"]["complete_rows"]
        rank=r["span"];src="literal_source";ii=list(range(25,25+len(records)))
        assert r["span_rows"]["coordinate_count"]==len(A[0])==38
        assert ii==r["span_rows"]["indices"]==[v["index"] for v in records]
    assert not rank["source_in_span"]
    for i,record,row in zip(ii,records,rows,strict=True):
        assert record["word"]==manifest[i]["word"]
        y=T.sumz(map(L.g,record["source_terms"]))
        assert y==L.g(record[src])
        words.append(tuple(record["word"]));A.append(list(map(L.g,row)));Y.append(y)
    cert=K.solve_affine(A,Y)
    assert cert==rank and not cert["source_in_span"]
    piv=cert["pivot_rows"];pc=cert["pivot_columns"]
    b={int(i):L.g(v) for i,v in cert["dual"].items()}
    dot=lambda v:L.dot(list(b.values()),[v[i] for i in b])
    target=dot(Y)
    assert target==L.g(cert["dual_value"]) and target!=Z
    assert all(dot(v)==Z for v in zip(*A,strict=True))
    invfile=root/"p05_full32_metric_d9_vector_cubic_collocation-20261203-hook-inventory.json"
    assert V.L.digest(invfile)==HANDOFF
    return (root,words,A,Y,piv,pc,dot,L.load(invfile)),ids,V.L.digest(path)


def quotient(A,piv,pc):
    return [L.thaw([A[j] for j in piv],pc,row)[0] for row in A]


def native_part(x,ps,tree,e,ed,rhs,rd,q,exe,n):
    # Keep the existing two-million-entry cache and fifteen-million-move
    # cap per native solve, bisect only the physical rows on a cap.
    def read(lo,hi):
        use=[];mp={}
        for i,(r,w,c,b) in enumerate(ps):
            if lo<=r<hi:mp[i]=len(use);use.append((r-lo,w,c,b))
        local={i:{mp[j]:v for j,v in m.items() if j in mp} for i,m in rhs.items()}
        local={i:m for i,m in local.items() if m}
        p=q.with_name(f"{q.name}-{lo}-{hi}.in")
        try:
            v,tag=E.native(x,use,tree,e,ed,local,rd,hi-lo,str(exe),p)
            return v,[dict(first=lo,last_exclusive=hi,**tag)]
        except RuntimeError as err:
            if hi-lo<2 or not str(err).startswith(("exact-dual-cache-cap","exact-dual-move-cap")):
                raise
            k=(lo+hi)//2
            v,L0=read(lo,k);z,L1=read(k,hi)
            return v+z,L0+L1
    return read(0,n)


def audit(receipt,output,bound=None):
    if bound:
        data0,prior,seal=extended_data(bound)
    else:
        data0=base_data();prior=[];seal=None
    root,words,A,Y,piv,pc,dot,inv=data0
    n=len(words);floor=len(pc);n0=len(A[0])
    r=L.load(receipt)
    assert r.get("continued_panel")==seal
    assert r["words"]==list(map(list,words)) and r["joined"]==JOINED and r["handoff"]==HANDOFF
    physical=physical_check()
    assert all(r["physical_polarization"][k]==json.loads(json.dumps(v)) for k,v in physical.items())
    x=HookSolver().x
    assert r["physical_polarization"]["packed_denominator"]==x.pd
    assert r["physical_polarization"]["packed_numerator"]==[
        [list(m),D.stringify(v)] for m,v in sorted(x.pol.items())]
    Qr=quotient(A,piv,pc)
    assert r["sealed_quotient"]["row_elimination"]==[L.stringify(q) for q in Qr]
    def proj(v):
        return [L.sub(z,L.dot(q,[v[j] for j in piv])) for q,z in zip(Qr,v,strict=True)]
    assert r["sealed_quotient"]["source"]==L.stringify(proj(Y))
    tested={tuple(d["id"]):list(map(L.g,d["full"])) for d in r["literal_reads"]}
    expected={(*z["highest_doubled"],*a) for z in inv["blocks"] for a in z["ids"]}
    assert len(tested)==len(r["literal_reads"]) and set(tested)<=expected
    for d,v in zip(r["literal_reads"],tested.values(),strict=True):
        q=proj(v)
        assert d["quotient"]==L.stringify(q) and d["sealed_dual_read"]==D.stringify(dot(v))
        assert dot(q)==dot(v)
    vectors=list(tested.values())
    Aq=[list(a)+list(v) for a,v in zip(A,zip(*vectors,strict=True),strict=True)]
    c=T.linear(Aq,Y,list(range(n)))
    assert c==r["membership"]
    qrank=c["rank"]-floor
    assert qrank==r["projected_quotient_rank"]
    out=dict(schema="p05-d9-hook-fixed64-arithmetic-audit-v1",parent=V.L.digest(receipt),
        rows=len(A),tested=len(tested),unread=sorted(expected-set(tested)-set(prior)),rank=c["rank"],
        augmented_rank=c["augmented_rank"],hook_quotient_rank=qrank,
        verified_physical_polarization=True,verified_all_full_quotients=True)
    if bound:
        out["schema"]="p05-d9-hook-continued-panel-arithmetic-audit-v1"
        out["prior_tested"]=len(prior)
    if c["source_in_span"]:
        solution=list(map(L.g,c["exact_coefficients"]))
        residual=[L.sub(v,L.dot(row,solution)) for v,row in zip(Y,Aq,strict=True)]
        assert residual==[Z]*n
        cert=X.membership([[r[j] for r in Aq] for j in c["pivot_columns"]],Y)
        assert cert["source_in_span"] and cert["det"]==r["membership_minor"]
        have={c:solution[i+n0] for i,c in enumerate(tested)}
        out.update(exact_joined_witness=c["exact_coefficients"],
            nonzero_hook_coefficients=[{"id":k,"value":D.stringify(v)} for k,v in have.items() if v!=Z],
            pivot_rows=cert["pivot_rows"],det=cert["det"])
        out["all_panel_residuals" if bound else "all_64_residuals"]=L.stringify(residual)
        if not bound:
            oldkeys=("nonzero_hook_coefficients","pivot_rows","det")
            final={k:out.pop(k) for k in oldkeys}
            out.update(final)
    else:
        d={int(i):L.g(v) for i,v in c["dual"].items()}
        a=list(d.values())
        assert all(L.dot(a,[Aq[i][j] for i in d])==Z for j in range(len(Aq[0])))
        value=L.dot(a,[Y[i] for i in d])
        assert value==L.g(c["dual_value"]) and value!=Z
        out["tested_family_dual"]={"support":c["dual"],"value":c["dual_value"]}
    output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("unread","exact_joined_witness","all_64_residuals")},
                     indent=2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--max-copies",type=int,default=47)
    p.add_argument("--audit",type=Path)
    p.add_argument("--bound-panel",type=Path,help="extend from a separately certified failed tested-span panel")
    args=p.parse_args();t=monotonic()
    args.work=args.work.resolve()
    if args.audit:
        audit(args.work/"receipt.json",args.audit,args.bound_panel)
        return
    args.work.mkdir(exist_ok=True)
    lock=(args.work/"lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if args.bound_panel:
        data,prior_ids,seal=extended_data(args.bound_panel)
    else:
        data=base_data();prior_ids=[];seal=None
    root,words,A,Y,piv,pc,dot,inv=data
    width=len(words);floor=len(pc)
    F=args.work/"receipt.json"
    out=L.load(F) if F.exists() else dict(schema="p05-d9-traceless-hook-fixed64-v1",
        joined=JOINED,handoff=HANDOFF,words=words,physical_polarization=physical_check(),
        literal_reads=[],blocks=[],blocked=[])
    assert out["joined"]==JOINED and out["handoff"]==HANDOFF
    if seal:
        out.setdefault("continued_panel",seal);out.setdefault("previous_hook_indices",prior_ids)
        assert out["continued_panel"]==seal
        out["panel_coefficient_rank"]=floor
        out["panel_width"]=width
    if out.get("membership",{}).get("source_in_span"):return
    def save():C.save(F,out,t)
    save()
    g=HookSolver();x=g.x
    out["physical_polarization"].update(cartesian_to_packed_argument="same k and ell as the sealed cubic frame",
        packed_weight=-2,exact_packed_young_trace_compact=True,packed_denominator=x.pd,
        packed_numerator=[[m,D.stringify(v)] for m,v in sorted(x.pol.items())])
    X.solve=E.E.solve
    if seal:
        geom=args.work/"gram-exact"
        if not geom.exists():
            subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                "-L/opt/homebrew/lib",Path(__file__).with_name("p05_full32_metric_d9_cubic_gram.cpp"),
                "-lflint","-o",geom],check=True)
        solver=type("Gram",(),{"gram":geom})()
        X.solve=lambda G,R:L.Evaluator.gram_solve(solver,G,R)
    M.patch_weights()
    ps=x.packets(words);desired={w for _,w,_,_ in ps}
    rrmap=defaultdict(list);p0=[];back={}
    for i,p in enumerate(ps):
        k=(p[1],tuple(sorted(p[2].items())))
        if k not in back:back[k]=len(p0);p0.append(p)
        rrmap[back[k]].append(i)
    out.update(packet_count=len(ps),unique_right_packets=len(p0))
    program=Path(__file__)
    for n,e,extra in (("p05_full32_metric_top_chart.cpp","solve",[]),
         ("p05_full32_metric_c10_dual_exact.cpp","dual-exact",
          ["-I/opt/homebrew/include","-L/opt/homebrew/lib","-lgmpxx","-lgmp"])):
        exe=args.work/e
        if not exe.exists():
            subprocess.run(["clang++","-O3","-std=c++17",program.with_name(n),*extra,"-o",exe],check=True)
    leftcache=archive_left(root,args.work)
    oldhook,parked=archive_hook_prior(root,args.work) if seal else ({},{})
    cache_bridge=None
    if seal and L.load(args.bound_panel)["schema"]=="p05-d9-fixed-panel-after80-v1":
        import p05_full32_metric_d9_hook_after80 as N
        source=args.bound_panel.parent
        lastfile=root/(N.PREFIX+".json")
        assert V.L.digest(lastfile)==N.PARENT
        for d in L.load(lastfile)["blocks"]:
            if not all(k in d for k in ("left","right","tree")):continue
            h=tuple(d["highest"]);nm="".join(map(str,h))
            left=source/"hook-input"/("left-cache" if d["left_reused"] else "")/nm
            right=source/"hook-input"/nm
            if (left/"E.out").is_file() and (right/"R.out").is_file():
                assert V.L.digest(left/"E.out")==d["left"]["output"]
                assert V.L.digest(right/"R.out")==d["right"]["output"]
                oldhook[h]=(left,d["left"],right,d["right"])
        N.inherit_cache(source/"right-cache",args.work/"right-cache")
        L.START=t
        cache_bridge=type("RightPackets",(),{"work":args.work,"x":x})()
    # Save the full quotient relative to the sealed joined pivots.
    Qr=quotient(A,piv,pc)
    def project(v):
        vs=[v[i] for i in piv]
        return [L.sub(a,L.dot(q,vs)) for a,q in zip(v,Qr,strict=True)]
    rY=project(Y)
    assert any(v!=Z for v in rY)
    out["sealed_quotient"]=dict(pivot_rows=piv,pivot_columns=pc,
                    source=L.stringify(rY),row_elimination=[L.stringify(r) for r in Qr])
    readids={tuple(d["id"]) for d in out["literal_reads"]}|set(prior_ids)
    done=0
    for b in inv["blocks"]:
        h=tuple(b["highest_doubled"]);nm="".join(map(str,h))
        choices=[(i,j) for i,j in b["ids"] if (*h,i,j) not in readids]
        if not choices:continue
        if h in parked:
            out["blocked"].append(dict(highest=h,stage="archived projected plan cap",ids=choices,error=parked[h]))
            continue
        if done>=args.max_copies:break
        H=tuple(Q(v,2) for v in h)
        need={w for w in desired if M.weight(H,w)}
        reduced_left_ok=h==(3,3,1,1,1) and b["right_ambient_slice"]<=13000
        if need and not b["ordinary_highest_eligible"] and not reduced_left_ok:
            out["blocked"].append(dict(highest=h,stage="ordinary highest preflight",
                exterior=b["exterior_slice"],right=b["right_ambient_slice"],ids=choices))
            continue
        status=dict(highest=h)
        out["blocks"].append(status)
        save()
        try:
            lc={}
            if need:
                if h in oldhook:le,em,re,rm=oldhook[h]
                else:
                    if h in leftcache:le,em=leftcache[h]
                    elif reduced_left_ok:
                        e,ed,em=reduced_left_from_archive(root,args.work,g,x)
                        lc[0]=(e,ed);le=None
                    else:
                        _,em=M.highest(g,b,False,args.work);le=args.work/nm
                    _,rm=M.highest(g,b,True,args.work);re=args.work/nm
                status.update(left=em,right=rm,left_reused=h in leftcache or h in oldhook or reduced_left_ok,
                              right_reused=h in oldhook)
                plan=V.F.FactoredPlan(g,H,need)
            else:
                plan=None
                status["all_physical_packet_weights_absent"]=sorted(desired)
            if plan:
                tf=args.work/(nm+"-tree.json")
                tf.write_text(json.dumps(plan.path)+"\n")
                status["tree"]=V.L.digest(tf)
            rc={}
            for i,j in choices:
                if done>=args.max_copies:break
                key=(*h,i,j)
                try:
                    if plan and i not in lc:lc[i]=HC.left(x,(*h,i,0),le,em)[:2]
                    if plan:e,ed=lc[i]
                    if plan:
                        if j not in rc:
                            R,rd,constraints=right_exact(x,h,re,rm,j)
                            if cache_bridge is None:
                                r,rp=L.read_right(x,R,p0,plan.path)
                            else:
                                r,rp=L.Evaluator.right_packet_cache(cache_bridge,nm+f"-right{j}",
                                    status["tree"],p0,plan.path,R,rd)
                            rhs={q:{i:v for k,v in a.items() for i in rrmap[k]} for q,a in r.items()}
                            rc[j]=(rhs,rd,rp,constraints)
                        rhs,rd,rp,constraints=rc[j]
                        v,eval_info=native_part(x,ps,plan.path,e,ed,rhs,rd,args.work/f"{nm}-{i}-{j}",
                                               args.work/"dual-exact",width)
                    else:
                        ed=rd=constraints=None
                        v=[Z]*width;rp={"weight_zero":True};eval_info=[]
                except (RuntimeError,AssertionError,subprocess.CalledProcessError) as err:
                    out["blocked"].append(dict(id=key,error=repr(err),stage="exact copy"))
                    save()
                    continue
                z=project(v)
                d=dict(id=key,full=L.stringify(v),quotient=L.stringify(z),
                       sealed_dual_read=D.stringify(dot(v)),highest_normalization=[ed,rd],
                       exact_right_constraints=constraints,exact_right_read=rp,exact_native=eval_info)
                out["literal_reads"].append(d);done+=1
                cols=[list(map(L.g,r["full"])) for r in out["literal_reads"]]
                Aq=[list(a)+list(v) for a,v in zip(A,zip(*cols,strict=True),strict=True)]
                out["membership"]=T.linear(Aq,Y,list(range(width)))
                out["projected_quotient_rank"]=out["membership"]["rank"]-floor
                save()
                print(key,d["sealed_dual_read"],out["membership"]["rank"],
                      out["membership"]["augmented_rank"],flush=True)
                if out["membership"]["source_in_span"]:
                    q=out["membership"]["pivot_columns"]
                    cert=X.membership([[r[j] for r in Aq] for j in q],Y)
                    assert cert["source_in_span"]
                    out["membership_minor"]=cert["det"]
                    out["membership_pivot_rows"]=cert["pivot_rows"]
                    out["all_source_residuals"]=cert["all_row_residuals"]
                    save()
                    return
        except (RuntimeError,AssertionError,subprocess.CalledProcessError) as err:
            status["blocker"]=repr(err)
            out["blocked"].append(dict(highest=h,error=repr(err),stage="highest or plan"))
            save()
    save()


if __name__=="__main__":
    main()
