#!/usr/bin/env python3
"""Sparse saved-witness holdout and exact tested-span escalation after manifest 24."""
from argparse import ArgumentParser
from collections import defaultdict
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tarfile
from time import monotonic

import p05_full32_metric_d9_hook_read as H
import p05_full32_metric_d9_join_collocation as J
import p05_full32_metric_d9_join_vector as V0
import p05_full32_metric_d9_cubic_collocation as L

C,D,E,M,X,V,T,W,Z=H.C,H.D,H.E,H.M,H.X,H.V,H.T,H.W,H.Z
PARENT="ff8b66c139eb873e7140f85d52b6b38e03bae1ca44dda99176ad5fed4d90610a"
AUDIT="f73fd3582c9756507c4156453f399b88dbf16c4fe69a3ae5edd59829ad71ce88"
PREFIX="p05_full32_metric_d9_hook_fixed64-20261203"
BASE=23
INITIAL_WIDTH=38


def data():
    root,words,a,y,_,_,_,_=H.base_data()
    f,g=root/(PREFIX+".json"),root/(PREFIX+"-audit.json")
    assert V.L.digest(f)==PARENT and V.L.digest(g)==AUDIT
    old=L.load(f); audit=L.load(g)
    ids=[tuple(r["id"]) for r in old["literal_reads"]]
    assert len(set(ids))==15
    h=[list(map(L.g,r["full"])) for r in old["literal_reads"]]
    A=[list(q)+list(r) for q,r in zip(a,zip(*h,strict=True),strict=True)]
    x=list(map(L.g,old["membership"]["exact_coefficients"]))
    assert len(A)==64 and all(len(r)==INITIAL_WIDTH for r in A) and len(x)==INITIAL_WIDTH
    assert all(L.dot(r,x)==b for r,b in zip(A,y,strict=True))
    assert old["membership"]["rank"]==old["membership"]["augmented_rank"]==audit["rank"]==13
    hold=root/"p05_full32_metric_d9_vector_cubic_collocation-20261203.json"
    assert V.L.digest(hold)==H.JOINED
    hold=L.load(hold)
    saved={}
    for b in hold["candidate_batches"]:
        for i,c,v in zip(b["indices"],b["cubic"],b["vector"],strict=True):
            if i in (25,26):saved[i]=list(map(L.g,c+v))
    assert list(saved)==[25,26]
    raw=gzip.decompress((root/"p05_full32_metric_d9_remaining_orbits-20261203-manifest.json.gz").read_bytes())
    assert sha256(raw).hexdigest()==L.MF
    manifest=json.loads(raw)["remaining"]
    return root,words,A,y,x,ids,old,saved,manifest


class HookReads:
    def __init__(self,root,work,old):
        self.work,self.old=work,old
        self.f=H.HookSolver()
        self.x=self.f.x
        M.patch_weights()
        self.gram=work/"gram-exact"
        self.exe=work/"dual-exact"
        self.high={}
        for fname,target,flags in (
            ("p05_full32_metric_d9_cubic_gram.cpp",self.gram,
              ["-I/opt/homebrew/include","-L/opt/homebrew/lib","-lflint"]),
            ("p05_full32_metric_c10_dual_exact.cpp",self.exe,
              ["-I/opt/homebrew/include","-L/opt/homebrew/lib","-lgmpxx","-lgmp"])
        ):
            if not target.exists():
                subprocess.run(["clang++","-O3","-std=c++17",Path(__file__).with_name(fname),*flags,
                                "-o",target],check=True)
        X.solve=lambda G,R:L.Evaluator.gram_solve(self,G,R)
        self.store=work/"hook-input"
        p=root/(PREFIX+"-input.tgz")
        assert V.L.digest(p)=="ec61d53d5a396c8887761dc193aeb146c4e04a22044d32d93343ca665c82a798"
        with tarfile.open(p) as arc:
            for m in arc.getmembers():
                if not m.name.endswith(("/E.out","/R.out","-tree.json")):continue
                f=self.store/m.name
                assert m.isfile() and f.resolve().is_relative_to(self.store.resolve())
                if not f.exists():
                    f.parent.mkdir(exist_ok=True,parents=True)
                    f.write_bytes(arc.extractfile(m).read())
        self.meta={tuple(a["highest"]):a for a in old["blocks"] if "right" in a and "tree" in a}

    def read(self,indices,words,ids):
        X.solve=lambda G,R:L.Evaluator.gram_solve(self,G,R)
        q=self.work/("hook-"+str(indices[0]))
        q.mkdir(exist_ok=True)
        ps=self.x.packets(words)
        short=[];lookup={};back=defaultdict(list)
        for i,p in enumerate(ps):
            k=(p[1],tuple(sorted(p[2].items())))
            if k not in lookup:lookup[k]=len(short);short.append(p)
            back[lookup[k]].append(i)
        want={w for _,w,_,_ in short}
        grouped=defaultdict(list)
        for key in ids:grouped[key[:5]].append(key)
        result={};notes=[]
        for h,group in grouped.items():
            nm="".join(map(str,h));tag=self.meta[h]
            left=self.store/("left-cache" if tag["left_reused"] else "")/nm
            right=self.store/nm
            file=self.store/(nm+"-tree.json")
            assert V.L.digest(file)==tag["tree"]
            tree=L.load(file)
            H0=tuple(L.Q(i,2) for i in h)
            need={w for w in want if M.weight(H0,w)}
            if not need<={w for w,p,r in tree}:tree=V.F.FactoredPlan(self.f,H0,need).path
            tfile=q/(nm+"-tree.json")
            tfile.write_text(json.dumps(tree)+"\n")
            todo={}
            for key in group:
                i,j=key[-2:]
                f=q/(f"{nm}-{i}-{j}.json")
                if f.exists():
                    rr=L.load(f);assert rr["indices"]==indices and rr["words"]==list(map(list,words))
                    result[key]=list(map(L.g,rr["values"]))
                    notes.append(dict(id=key,file=str(f.relative_to(self.work)),sha256=V.L.digest(f)))
                else:
                    todo[key]=f
            rc={}
            for key,f in todo.items():
                i,j=key[-2:]
                if key not in self.high:
                    e,ed=E.lift_left(self.x,h,left,tag["left"],i)
                    R,rd,cons=H.right_exact(self.x,h,right,tag["right"],j)
                    self.high[key]=e,ed,R,rd,cons
                e,ed,R,rd,cons=self.high[key]
                if j not in rc:
                    raw,cert=L.read_right(self.x,R,short,tree)
                    rhs={n:{i:v for k,v in b.items() for i in back[k]} for n,b in raw.items()}
                    rc[j]=rhs,cert
                rhs,cert=rc[j]
                v,details=H.native_part(self.x,ps,tree,e,ed,rhs,rd,q/f"{nm}-{i}-{j}",
                                       self.exe,len(words))
                rr=dict(id=key,indices=indices,words=words,values=L.stringify(v),
                    highest_scales=[ed,rd],right_constraints=cons,right=cert,exact_native=details,
                    tree_sha256=V.L.digest(tfile))
                C.save(f,rr,START)
                result[key]=v
                notes.append(dict(id=key,file=str(f.relative_to(self.work)),sha256=V.L.digest(f)))
        return [result[key] for key in ids],notes


def cubic_reads(root,work,indices,words,select=None):
    f=root/(L.PREFIX+"-audit.json")
    assert V.L.digest(f)==L.AUDIT
    u=L.load(f)["cubic_copy_ids"]
    if select is not None:u=[u[i] for i in select]
    if not u:return [[] for w in words],[]
    work.mkdir(exist_ok=True)
    obj=L.Evaluator(root,work,list(map(tuple,u)))
    return obj.read(indices,words)


def solve_affine(A,Y):
    rank=T.linear(A,Y,list(range(len(A))))
    pc=rank["pivot_columns"];width=len(A[0])
    basis=[list(r) for r in zip(*A,strict=True)]
    minor=X.membership([basis[j] for j in pc],Y)
    p=minor["pivot_rows"]
    assert minor["source_in_span"]==rank["source_in_span"]
    P=[[A[i][j] for i in p] for j in pc]
    kernel=[]
    for j in range(width):
        if j in pc:continue
        u=L.express(P,[W.neg(A[i][j]) for i in p])
        v=[Z]*width;v[j]=(1,0)
        for k,z in zip(pc,u,strict=True):v[k]=z
        assert all(L.dot(row,v)==Z for row in A)
        kernel.append(L.stringify(v))
    out=dict(rank,minor=minor["det"],pivot_rows=p,free_kernel=kernel,free_dimensions=width-len(pc))
    if rank["source_in_span"]:
        a=list(map(L.g,rank["exact_coefficients"]))
        assert [L.dot(r,a) for r in A]==Y
        out["all_residuals"]=L.stringify([Z]*len(Y))
    else:
        h={int(k):L.g(v) for k,v in rank["dual"].items()}
        assert all(L.dot(list(h.values()),[c[i] for i in h])==Z for c in basis)
        assert L.dot(list(h.values()),[Y[i] for i in h])==L.g(rank["dual_value"])!=Z
    return out


def audit(work,output):
    root,words,A,Y,x,ids,old,cache,manifest=data()
    file=work/"receipt.json";r=L.load(file)
    assert r["parent"]==PARENT and r["audit"]==AUDIT and r["manifest"]==L.MF
    assert r["common_coefficients"]==L.stringify(x) and r["hook_ids"]==list(map(list,ids))
    live=[j for j,v in enumerate(x[BASE:]) if v!=Z]
    assert len(r["rows"])==r["next_manifest"]-25
    batch={}
    for b in r["batches"]:
        ii=b["indices"];ww=[manifest[i]["word"] for i in ii]
        assert b.get("words",ww)==ww
        hn={}
        for u in b["hook_reads"]:
            f=work/u["file"];assert V.L.digest(f)==u["sha256"]
            h=L.load(f)
            assert h["indices"]==ii and h["words"]==ww and h["id"]==u["id"]
            hn[tuple(h["id"])]=h["values"]
        n=list(map(list,zip(*(hn[ids[j]] for j in live),strict=True)))
        assert b.get("hook_cols",n)==n
        if b["cubic_vector_reused"]:
            c=[L.dot(cache[i],x[:BASE]) for i in ii]
        else:
            m={};select=b["sparse_cubic_indices"]
            assert select==[j for j in range(20) if x[j]!=Z]
            for u in b["cubic_stage"]:
                f=work/"cubic-witness"/u["file"]
                assert V.L.digest(f)==u["sha256"]
                e=L.load(f)
                assert e["indices"]==ii and e["words"]==ww
                for j,z in e["columns"].items():
                    assert int(j) not in m
                    m[int(j)]=z["full"]
            assert sorted(m)==list(range(len(select)))
            Q=[list(z) for z in zip(*(m[j] for j in sorted(m)),strict=True)]
            assert Q==b["sparse_cubic_values"]
            vv=b["sparse_vector_values"]
            c=[W.add(L.dot(list(map(L.g,u)),[x[j] for j in select]),
                L.dot(list(map(L.g,v)),x[20:23])) for u,v in zip(Q,vv,strict=True)]
        assert b.get("cubic_vector_witness",L.stringify(c))==L.stringify(c)
        for i,u,z in zip(ii,c,n,strict=True):
            assert i not in batch
            batch[i]=W.add(u,L.dot(list(map(L.g,z)),[x[BASE+j] for j in live]))
    target=[]
    for i,q in enumerate(r["rows"],25):
        assert q["index"]==i and q["word"]==manifest[i]["word"] and q["orbit_rows"]==manifest[i]["rows"]
        terms=list(map(L.g,q["source_terms"]))
        assert len(terms)==sum(1 for _ in D.paths())
        b=T.sumz(terms)
        assert b==L.g(q["literal_source"]) and batch[i]==L.g(q["prediction"])
        assert L.sub(b,batch[i])==L.g(q["residual"])
        if q is not r["rows"][-1]:assert L.g(q["residual"])==Z
        target.append(b)
    if r.get("mismatch"):
        assert r["mismatch"]==r["rows"][-1] and L.g(r["mismatch"]["residual"])!=Z
    else:assert all(L.g(z["residual"])==Z for z in r["rows"])
    result=dict(schema="p05-d9-hook-holdout-arithmetic-audit-v1",parent=V.L.digest(file),
        verified_source_prediction_terms=len(target),candidate_reads=sorted(batch),
        initial_kernel=INITIAL_WIDTH-13,mismatch=r.get("mismatch"))
    if r.get("span"):
        raw=r["span_rows"];ii=raw["indices"]
        basis=raw["complete_rows"]
        assert ii==[q["index"] for q in r["rows"]]
        allv={}
        for u in raw["hook_stage_receipts"]:
            f=work/u["file"];assert V.L.digest(f)==u["sha256"]
            z=L.load(f)
            assert z["indices"]==ii and z["id"]==u["id"]
            allv[tuple(u["id"])]=z["values"]
        for k,j in enumerate(live):allv[ids[j]]=[z["hook_witness_reads"][k] for z in r["rows"]]
        assert set(allv)==set(ids)
        cub={}
        newly_bound=[i for i in ii if i not in cache]
        for u in raw["cubic_stage"]:
            f=work/"cubic-full"/u["file"];assert V.L.digest(f)==u["sha256"]
            z=L.load(f)
            assert z["indices"]==newly_bound
            assert z["words"]==[manifest[i]["word"] for i in newly_bound]
            for k,v in z["columns"].items():
                assert int(k) not in cub
                cub[int(k)]=v["full"]
        if newly_bound:assert sorted(cub)==list(range(20))
        for k,(i,row) in enumerate(zip(ii,basis,strict=True)):
            if i in cache:assert row[:BASE]==L.stringify(cache[i])
            else:assert row[:20]==[cub[j][newly_bound.index(i)] for j in range(20)]
            assert row[BASE:]==[allv[j][k] for j in ids]
        ext=A+[list(map(L.g,v)) for v in basis]
        cert=solve_affine(ext,Y+target)
        assert cert==r["span"]
        result.update(span_rank=cert["rank"],augmented_rank=cert["augmented_rank"],
            affine_kernel=cert["free_dimensions"],span_rows=len(ext),minor=cert["minor"])
        if cert["source_in_span"]:
            result["all_source_residuals"]=cert["all_residuals"]
            result["exact_witness"]=cert["exact_coefficients"]
        else:
            result.update(dual=cert["dual"],dual_source=cert["dual_value"],covered_hook_ids=ids)
    output.write_text(json.dumps(result,indent=2)+"\n")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--through",type=int,default=26)
    p.add_argument("--span",action="store_true")
    p.add_argument("--audit",type=Path)
    a=p.parse_args()
    a.work=a.work.resolve()
    if a.audit:
        audit(a.work,a.audit)
        return
    a.work.mkdir(exist_ok=True)
    lock=(a.work/"lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    L.START=START
    root,words,A,Y,x,ids,old,cache,manifest=data()
    f=a.work/"receipt.json"
    r=L.load(f) if f.exists() else dict(schema="p05-d9-vector-cubic-hook-holdout-v1",
            parent=PARENT,audit=AUDIT,manifest=L.MF,next_manifest=25,
            common_coefficients=L.stringify(x),initial_rank=13,initial_kernel=INITIAL_WIDTH-13,
            hook_ids=ids,rows=[],batches=[])
    assert r["parent"]==PARENT and r["audit"]==AUDIT
    def save():C.save(f,r,START)
    engine=None
    live=[i for i,v in enumerate(x[BASE:]) if v!=Z]
    assert len(live)==1
    if not r.get("mismatch"):
        reader=C.O.O.Reader()
        while not r.get("mismatch") and r["next_manifest"]<=min(a.through,len(manifest)-1):
            start=r["next_manifest"]
            batch=next((b for b in r["batches"] if start in b["indices"]),None)
            if batch is None:
                inherited=start in cache
                ii=list(range(start,min(a.through+1,27 if inherited else start+6,len(manifest))))
                ww=[tuple(manifest[i]["word"]) for i in ii]
                if engine is None:engine=HookReads(root,a.work,old)
                try:
                    hook,proof=engine.read(ii,ww,[ids[j] for j in live])
                    cids=[i for i in range(20) if x[i]!=Z]
                    vids=[i for i in range(20,23) if x[i]!=Z]
                    if inherited:
                        cv=[L.dot(cache[i],x[:BASE]) for i in ii]
                        cube_stage=[];cube=[];vec=[]
                    else:
                        cube,cube_stage=cubic_reads(root,a.work/"cubic-witness",ii,ww,cids)
                        vec=[V0.vec(reader,w) if vids else [Z]*3 for w in ww]
                        cv=[W.add(L.dot(q,[x[j] for j in cids]),
                                  L.dot([v[j-20] for j in vids],[x[j] for j in vids]))
                            for q,v in zip(cube,vec,strict=True)]
                except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
                    r["blocker"]=dict(stage="sparse candidate",index=start,error=repr(e))
                    save()
                    return
                batch=dict(indices=ii,words=ww,cubic_vector_reused=inherited,
                    sparse_cubic_indices=cids,sparse_vector_indices=vids,cubic_stage=cube_stage,
                    sparse_cubic_values=[L.stringify(v) for v in cube],
                    sparse_vector_values=[L.stringify(v) for v in vec],hook_reads=proof,hook_cols=[L.stringify(b) for b in zip(*hook,strict=True)],
                    cubic_vector_witness=L.stringify(cv))
                r["batches"].append(batch)
                r.pop("blocker",None)
                save()
            for i,w,c,b in zip(batch["indices"],batch["words"],batch["cubic_vector_witness"],
                               batch["hook_cols"],strict=True):
                if i<start:continue
                b=list(map(L.g,b))
                y=W.add(L.g(c),L.dot(b,[x[BASE+j] for j in live]))
                start_work=reader.work
                try:
                    terms=[reader.read_sparse(path,tuple(w)) for path in D.paths()]
                except (RuntimeError,AssertionError) as e:
                    r["blocker"]=dict(stage="literal source",index=i,error=repr(e))
                    save()
                    return
                u=T.sumz(terms);res=L.sub(u,y)
                row=dict(index=i,word=w,orbit_rows=manifest[i]["rows"],literal_source=D.stringify(u),
                    source_terms=L.stringify(terms),prediction=D.stringify(y),residual=D.stringify(res),
                    hook_witness_reads=L.stringify(b),source_work=reader.work-start_work)
                r["rows"].append(row);r["next_manifest"]=i+1
                if res!=Z:r["mismatch"]=row
                save()
                if res!=Z:break
    if a.span and r.get("mismatch") and "span" not in r:
        if engine is None:engine=HookReads(root,a.work,old)
        ii=[x["index"] for x in r["rows"]]
        ww=[tuple(x["word"]) for x in r["rows"]]
        missing=[j for j in range(len(ids)) if j not in live]
        try:
            vals,notes=engine.read(ii,ww,[ids[j] for j in missing])
        except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
            r["blocker"]=dict(stage="tested hook span",indices=ii,error=repr(e))
            save()
            return
        v={j:c for j,c in zip(missing,vals,strict=True)}
        for p,j in enumerate(live):
            v[j]=[L.g(row["hook_witness_reads"][p]) for row in r["rows"]]
        v=[v[j] for j in range(len(ids))]
        unpublished=[i for i in ii if i not in cache]
        if unpublished:
            ww= [tuple(manifest[i]["word"]) for i in unpublished]
            reader=C.O.O.Reader()
            try:
                fresh,cc=cubic_reads(root,a.work/"cubic-full",unpublished,ww)
            except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
                r["blocker"]=dict(stage="tested cubic span",indices=unpublished,error=repr(e))
                save()
                return
            for i,w,c in zip(unpublished,ww,fresh,strict=True):
                cache[i]=c+V0.vec(reader,w)
        else:cc=[]
        bonus=[cache[i]+list(c) for i,c in zip(ii,zip(*v,strict=True),strict=True)]
        extended=A+bonus
        target=Y+[L.g(x["literal_source"]) for x in r["rows"]]
        for h,b in zip(v,ids,strict=True):
            if ids.index(b) not in live:continue
            j=live.index(ids.index(b))
            assert [x["hook_witness_reads"][j] for x in r["rows"]]==L.stringify(h)
        r["span"]=solve_affine(extended,target)
        r.pop("blocker",None)
        r["span_rows"]=dict(indices=ii,hook_stage_receipts=notes,cubic_stage=cc,
            complete_rows=[L.stringify(c) for c in bonus],coordinate_count=INITIAL_WIDTH)
        save()
    save()


if __name__=="__main__":
    START=monotonic()
    main()
