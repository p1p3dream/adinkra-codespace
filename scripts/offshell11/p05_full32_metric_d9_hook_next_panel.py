#!/usr/bin/env python3
"""Bounded disjoint manifest panel after the sealed 68-row hook repair."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import monotonic
import fcntl
import json
import subprocess

import p05_full32_metric_d9_hook_collocation as K
import p05_full32_metric_d9_hook_read as H
import p05_full32_metric_d9_cubic_collocation as L
import p05_full32_metric_d9_join_vector as V0

C,D,M,T,V,W,X,Z=K.C,K.D,K.M,K.T,K.V,K.W,K.X,K.Z
START_INDEX=29
LIMIT=41
PARENT="9496d4a6da35667862ee9166f405dd307dba7b677948a3f3450365306e63350a"
PARENT_AUDIT="a3743319429aacdf989140c1fc26b465586707734c04de0741ad59f120ec26ac"
HOLDOUT="af7e7fd0b18595ed9933df34eb97f2d599fa4a7d89f357acf035548318760d56"
OLD_PREFIX="p05_full32_metric_d9_hook_fixed68-20261203"


def data():
    root,words,A,Y,_,ids,old,_,manifest=K.data()
    hand=root/"p05_full32_metric_d9_hook_collocation-20261203.json"
    src,aa=root/(OLD_PREFIX+".json"),root/(OLD_PREFIX+"-audit.json")
    assert V.L.digest(hand)==HOLDOUT and V.L.digest(src)==PARENT and V.L.digest(aa)==PARENT_AUDIT
    prev=L.load(hand);repair=L.load(src);audit=L.load(aa)
    assert repair["continued_panel"]==HOLDOUT and audit["rank"]==audit["augmented_rank"]==14
    for q,r in zip(prev["rows"],prev["span_rows"]["complete_rows"],strict=True):
        words.append(tuple(q["word"]));A.append(list(map(L.g,r)));Y.append(L.g(q["literal_source"]))
    assert len(A)==len(words)==len(Y)==68 and repair["words"]==list(map(list,words))
    ids=ids+[tuple(q["id"]) for q in repair["literal_reads"]]
    cols=[list(map(L.g,q["full"])) for q in repair["literal_reads"]]
    A=[list(a)+list(z) for a,z in zip(A,zip(*cols,strict=True),strict=True)]
    x=list(map(L.g,repair["membership"]["exact_coefficients"]))
    assert len(ids)==len(set(ids))==18 and len(x)==len(A[0])==41
    assert [L.dot(r,x) for r in A]==Y
    seed={}
    for b in prev["batches"]:
        if b["cubic_vector_reused"]:continue
        for i,u,v,g in zip(b["indices"],b["sparse_cubic_values"],b["sparse_vector_values"],
                           b["hook_cols"],strict=True):
            if i<START_INDEX:continue
            seed[i]=dict(cub={j:t for j,t in zip(b["sparse_cubic_indices"],u,strict=True)},
                vec=v,hook={tuple(old["literal_reads"][-1]["id"]):g[0]})
    assert list(seed)==[29,30,31,32]
    return root,words,A,Y,x,ids,old,manifest,seed


class SharedHook(K.HookReads):
    def __init__(self,root,work,old):
        super().__init__(root,work,old)
        L.START=START

    def read(self,indices,words,ids):
        # Same normalized right copy and identical transported packet share
        # one exact right solve across all bounded subpanels.
        X.solve=lambda G,R:L.Evaluator.gram_solve(self,G,R)
        q=self.work/("hook-"+str(indices[0]))
        q.mkdir(exist_ok=True)
        ps=self.x.packets(words);short=[];lookup={};back={}
        for n,p in enumerate(ps):
            k=(p[1],tuple(sorted(p[2].items())))
            if k not in lookup:lookup[k]=len(short);short.append(p);back[lookup[k]]=[]
            back[lookup[k]].append(n)
        want={w for _,w,_,_ in short}
        grouped={}
        for key in ids:grouped.setdefault(key[:5],[]).append(key)
        result={};notes=[]
        for h,group in grouped.items():
            nm="".join(map(str,h));tag=self.meta[h]
            left=self.store/("left-cache" if tag["left_reused"] else "")/nm
            right=self.store/nm
            file=self.store/(nm+"-tree.json")
            assert V.L.digest(file)==tag["tree"]
            tree=L.load(file);H0=tuple(L.Q(i,2) for i in h)
            need={w for w in want if M.weight(H0,w)}
            if not need<={w for w,p,r in tree}:tree=V.F.FactoredPlan(self.f,H0,need).path
            tfile=q/(nm+"-tree.json")
            tfile.write_text(json.dumps(tree)+"\n")
            digest=V.L.digest(tfile)
            rc={}
            for key in group:
                i,j=key[-2:]
                f=q/(f"{nm}-{i}-{j}.json")
                if f.exists():
                    rr=L.load(f)
                    assert rr["indices"]==indices and rr["words"]==list(map(list,words))
                    v=list(map(L.g,rr["values"]))
                else:
                    if key not in self.high:
                        e,ed=K.E.lift_left(self.x,h,left,tag["left"],i)
                        R,rd,cons=H.right_exact(self.x,h,right,tag["right"],j)
                        self.high[key]=e,ed,R,rd,cons
                    e,ed,R,rd,cons=self.high[key]
                    if j not in rc:
                        v,cert=L.Evaluator.right_packet_cache(self,nm+f"-right{j}",digest,short,tree,R,rd)
                        rhs={n:{i:b for k,b in v1.items() for i in back[k]} for n,v1 in v.items()}
                        rc[j]=rhs,cert
                    rhs,cert=rc[j]
                    v,details=H.native_part(self.x,ps,tree,e,ed,rhs,rd,q/f"{nm}-{i}-{j}",
                                            self.exe,len(words))
                    rr=dict(id=key,indices=indices,words=words,values=L.stringify(v),
                        highest_scales=[ed,rd],right_constraints=cons,right=cert,exact_native=details,
                        tree_sha256=digest)
                    C.save(f,rr,START)
                result[key]=v
                notes.append(dict(id=key,file=str(f.relative_to(self.work)),sha256=V.L.digest(f)))
        return [result[key] for key in ids],notes


def exact_panel(r,A,Y,manifest):
    frozen=K.solve_affine(A,Y)
    assert frozen["rank"]==frozen["augmented_rank"]==14
    assert frozen["free_dimensions"]==27
    rows=[list(a) for a in A];source=Y.copy()
    for i,z in enumerate(r["rows"],START_INDEX):
        assert z["index"]==i and z["row_id"]==len(rows)
        assert tuple(z["word"])==tuple(manifest[i]["word"])
        row=list(map(L.g,z["candidate"]))
        v=T.sumz(map(L.g,z["source_terms"]))
        assert v==L.g(z["literal_source"])
        rows.append(row);source.append(v)
    return frozen,K.solve_affine(rows,source)


def audit(work,output):
    root,words,A,Y,x,ids,old,manifest,seed=data()
    f=work/"receipt.json";r=L.load(f)
    assert r["parent"]==PARENT and r["holdout"]==HOLDOUT and r["manifest"]==L.MF
    assert r["prefix_kernel_dimension"]==27 and r["prefix_hook_ids"]==list(map(list,ids))
    panels={}
    for b in r["candidate_panels"]:
        ii=b["indices"];ww=b["words"]
        assert ww==[manifest[i]["word"] for i in ii]
        h={}
        for z in b["hook_stages"]:
            f0=work/z["file"];assert V.L.digest(f0)==z["sha256"]
            q=L.load(f0);assert q["indices"]==ii and q["words"]==ww and z["id"]==q["id"]
            h[tuple(z["id"])]=q["values"]
        c={}
        for z in b["cubic_stages"]:
            f0=work/"cubic"/z["file"];assert V.L.digest(f0)==z["sha256"]
            q=L.load(f0);assert q["indices"]==ii and q["words"]==ww
            for j,a in q["columns"].items():
                col=b["cubic_read_indices"][int(j)]
                assert col not in c
                c[col]=a["full"]
        for n,(i,v,row) in enumerate(zip(ii,b["vector"],b["full"],strict=True)):
            assert i not in panels
            C0=[c[j][n] if j in c else seed[i]["cub"][j] for j in range(20)]
            H0=[h[j][n] if j in h else seed[i]["hook"][j] for j in ids]
            if i in seed:assert v==seed[i]["vec"]
            assert row==C0+v+H0
            panels[i]=row
    for z in r["rows"]:
        row=panels[z["index"]]
        assert z["candidate"]==row
        t=list(map(L.g,row))
        q=L.dot(t,x)
        assert q==L.g(z["frozen_prediction"])
        assert L.sub(L.g(z["literal_source"]),q)==L.g(z["frozen_residual"])
    frozen,cert=exact_panel(r,A,Y,manifest)
    assert frozen==r["prefix_affine"] and cert==r["panel_affine"]
    out=dict(schema="p05-d9-fixed-panel-after68-arithmetic-audit-v1",
        parent=V.L.digest(f),prior_kernel=27,new_rows=len(r["rows"]),panel_rows=68+len(r["rows"]),
        rank=cert["rank"],augmented_rank=cert["augmented_rank"],minor=cert["minor"],
        final_kernel=cert["free_dimensions"],source_in_span=cert["source_in_span"])
    if cert["source_in_span"]:
        out.update(witness=cert["exact_coefficients"],literal_residuals=cert["all_residuals"])
    else:
        out.update(dual=cert["dual"],dual_source=cert["dual_value"],covered_hook_ids=ids)
    output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("witness","literal_residuals","dual","covered_hook_ids")},indent=2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--through",type=int,default=40)
    p.add_argument("--audit",type=Path)
    args=p.parse_args()
    q=args.work.resolve()
    if args.audit:
        audit(q,args.audit);return
    assert START_INDEX<=args.through<LIMIT
    q.mkdir(exist_ok=True)
    lock=(q/"lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    L.START=START
    root,words,A,Y,x,ids,old,manifest,seed=data()
    f=q/"receipt.json"
    r=L.load(f) if f.exists() else dict(schema="p05-d9-fixed-panel-after68-v1",
         parent=PARENT,parent_audit=PARENT_AUDIT,holdout=HOLDOUT,manifest=L.MF,
         prefix_kernel_dimension=27,prefix_hook_ids=ids,first_manifest=START_INDEX,
         next_manifest=START_INDEX,rows=[],candidate_panels=[])
    assert r["parent"]==PARENT and r["holdout"]==HOLDOUT
    r.pop("blocker",None)
    def save():C.save(f,r,START)
    save()
    reader=C.O.O.Reader()
    hook=None
    while r["next_manifest"]<=args.through:
        n0=r["next_manifest"]
        b=next((b for b in r["candidate_panels"] if n0 in b["indices"]),None)
        if b is None:
            stop=min(args.through+1,33 if n0<33 else n0+8)
            ii=list(range(n0,stop));ww=[tuple(manifest[i]["word"]) for i in ii]
            reuse=all(i in seed for i in ii)
            cin=[j for j in range(20) if not reuse or j not in seed[n0]["cub"]]
            hin=[j for j in ids if not reuse or j not in seed[n0]["hook"]]
            try:
                cs,cproof=K.cubic_reads(root,q/"cubic",ii,ww,cin)
                if hook is None:hook=SharedHook(root,q,old)
                hs,hproof=hook.read(ii,ww,hin)
                vv=[list(map(L.g,seed[i]["vec"])) if reuse else V0.vec(reader,w)
                    for i,w in zip(ii,ww,strict=True)]
            except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
                r["blocker"]=dict(stage="complete panel candidate",index=n0,desired=ii,error=repr(e))
                save();break
            hcols=dict(zip(hin,hs,strict=True))
            panel=[]
            for t,(i,v,c) in enumerate(zip(ii,vv,cs,strict=True)):
                d=dict(zip(cin,c,strict=True))
                cube=[d[j] if j in d else L.g(seed[i]["cub"][j]) for j in range(20)]
                forms=[hcols[j][t] if j in hcols else L.g(seed[i]["hook"][j]) for j in ids]
                panel.append(L.stringify(cube+list(v)+forms))
            b=dict(indices=ii,words=ww,prior_sparse_rows_reused=reuse,cubic_read_indices=cin,
                   cubic_stages=cproof,hook_stages=hproof,vector=[L.stringify(v) for v in vv],full=panel)
            r["candidate_panels"].append(b);save()
        for i,w,c in zip(b["indices"],b["words"],b["full"],strict=True):
            if i<n0:continue
            v=list(map(L.g,c));p0=L.dot(v,x)
            work=reader.work
            try:
                terms=[reader.read_sparse(a,tuple(w)) for a in D.paths()]
            except (RuntimeError,AssertionError) as e:
                r["blocker"]=dict(stage="literal source",index=i,error=repr(e));save();break
            y=T.sumz(terms)
            r["rows"].append(dict(index=i,row_id=68+i-START_INDEX,word=w,
                orbit_rows=manifest[i]["rows"],candidate=c,source_terms=L.stringify(terms),
                literal_source=D.stringify(y),frozen_prediction=D.stringify(p0),
                frozen_residual=D.stringify(L.sub(y,p0)),source_work=reader.work-work))
            r["next_manifest"]=i+1
            save()
        if r.get("blocker"):break
    r["prefix_affine"],r["panel_affine"]=exact_panel(r,A,Y,manifest)
    r["requested_last"]=args.through
    r["complete_requested_panel"]=r["next_manifest"]==args.through+1
    save()


if __name__=="__main__":
    START=monotonic()
    main()
