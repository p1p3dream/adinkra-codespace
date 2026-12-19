#!/usr/bin/env python3
"""A disjoint, source-independent 57-coordinate test panel after the 80-row repair."""
from argparse import ArgumentParser
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
from time import monotonic

import p05_full32_metric_d9_cubic_collocation as L
import p05_full32_metric_d9_hook_collocation as K
import p05_full32_metric_d9_hook_next_panel as N
import p05_full32_metric_d9_join_vector as V0

C,D,T,V,W,Z=K.C,K.D,K.T,K.V,K.W,K.Z
PARENT="a71a39fbc77809990732e337006ffeb496800e35e90f8e046db38a0ebabda1c5"
PARENT_AUDIT="5d2abf267f16418eaf9bc0c18463b1a5fedefd42442147d3b3b33957ab2590e4"
LAST_PANEL="823217b593ddff23f3dbbfd4145e7feff59d50931def3968891dc2a840ffe03a"
PREFIX="p05_full32_metric_d9_hook_fixed80-20261203"
SELECTED=(41,42,58,84,93,117)


def data():
    root,words,A,Y,_,ids,old,manifest,_=N.data()
    f=root/(PREFIX+".json");audit=root/(PREFIX+"-audit.json")
    p=root/"p05_full32_metric_d9_hook_panel29_40-20261203.json"
    assert V.L.digest(f)==PARENT and V.L.digest(audit)==PARENT_AUDIT and V.L.digest(p)==LAST_PANEL
    r=L.load(f);b=L.load(p)
    assert r["continued_panel"]==LAST_PANEL and len(b["rows"])==12
    for i,q in enumerate(b["rows"],29):
        assert q["index"]==i and q["row_id"]==len(A)
        words.append(tuple(q["word"]));A.append(list(map(L.g,q["candidate"])))
        Y.append(L.g(q["literal_source"]))
    assert len(A)==len(Y)==len(words)==80 and r["words"]==list(map(list,words))
    ids=ids+[tuple(q["id"]) for q in r["literal_reads"]]
    assert len(ids)==len(set(ids))==34
    ext=[list(map(L.g,q["full"])) for q in r["literal_reads"]]
    A=[a+list(b) for a,b in zip(A,zip(*ext,strict=True),strict=True)]
    x=list(map(L.g,r["membership"]["exact_coefficients"]))
    assert len(x)==len(A[0])==57 and r["membership"]["rank"]==r["membership"]["augmented_rank"]==15
    assert [L.dot(a,x) for a in A]==Y
    return root,words,A,Y,x,ids,old,manifest,r


def inherit_cache(src,dst):
    images=sorted(src.glob("*.json"))
    if not images:return 0
    dst.mkdir(exist_ok=True,parents=True)
    n=0
    for p in images:
        q=dst/p.name
        if q.exists():continue
        try:os.link(p,q)
        except FileExistsError:continue
        n+=1
    return n


class PanelHook(N.SharedHook):
    def __init__(self,root,work,old,last,high):
        super().__init__(root,work,old)
        for d in last["blocks"]:
            if not all(k in d for k in ("left","right","tree")):continue
            h=tuple(d["highest"]);nm="".join(map(str,h))
            left=self.store/("left-cache" if d["left_reused"] else "")/nm
            left.mkdir(exist_ok=True,parents=True)
            right=self.store/nm;right.mkdir(exist_ok=True,parents=True)
            def bind(dest,choices,digest):
                if not dest.exists():
                    src=next((q for q in choices if q.is_file() and V.L.digest(q)==digest),None)
                    if src is None:raise RuntimeError(("sealed hook artifact missing",nm,dest.name,digest))
                    shutil.copyfile(src,dest)
                assert V.L.digest(dest)==digest
            bind(left/"E.out",[high/nm/"E.out",high/"left-cache"/nm/"E.out",
                  high/"prior-hook"/nm/"E.out",high/"prior-hook"/"left-cache"/nm/"E.out"],d["left"]["output"])
            bind(right/"R.out",[high/nm/"R.out",high/"prior-hook"/nm/"R.out"],d["right"]["output"])
            bind(self.store/(nm+"-tree.json"),[high/(nm+"-tree.json")],d["tree"])
            self.meta[h]=d


def decide(A,Y,r,V0s):
    start=K.solve_affine(A,Y)
    assert start["rank"]==start["augmented_rank"]==15 and start["free_dimensions"]==42
    ordered=r["source"]
    rows=[list(map(L.g,V0s[q["manifest_index"]])) for q in ordered]
    target=[T.sumz(map(L.g,q["source_terms"])) for q in ordered]
    assert L.stringify(target)==[z["value"] for z in ordered]
    return start,K.solve_affine(A+rows,Y+target)


def audit(work,output):
    root,words,A,Y,x,ids,old,manifest,last=data()
    f=work/"receipt.json";r=L.load(f)
    assert r["parent"]==PARENT and r["panel_parent"]==LAST_PANEL
    candidates=L.load(work/"candidate.json")
    assert V.L.digest(work/"candidate.json")==r["candidate_digest"]
    assert V.L.digest(work/"source.json")==r["source_digest"]
    assert L.load(work/"source.json")==r["source"]
    lookup={i:c for i,c in zip(candidates["indices"],candidates["complete_rows"],strict=True)}
    assert candidates["indices"]==r["manifest_indices"]==[z["manifest_index"] for z in r["source"]]
    h={}
    for tag in candidates["hook"]:
        p=work/tag["file"];assert V.L.digest(p)==tag["sha256"]
        q=L.load(p);assert q["indices"]==r["manifest_indices"] and q["id"]==tag["id"]
        h[tuple(q["id"])]=q["values"]
    cub={}
    for tag in candidates["cubic"]:
        p=work/"cubic"/tag["file"];assert V.L.digest(p)==tag["sha256"]
        t=L.load(p);assert t["indices"]==r["manifest_indices"]
        for j,s in t["columns"].items():
            assert int(j) not in cub
            cub[int(j)]=s["full"]
    assert len(h)==34 and len(cub)==20
    for j,(z,v) in enumerate(zip(r["source"],candidates["vector"],strict=True)):
        i=z["manifest_index"]
        b=[cub[k][j] for k in range(20)]+v+[h[k][j] for k in ids]
        assert lookup[i]==b and z["word"]==manifest[i]["word"]
        pred=L.dot(list(map(L.g,b)),x)
        assert pred==L.g(z["frozen_prediction"])
        assert L.sub(L.g(z["value"]),pred)==L.g(z["frozen_residual"])
    prefix,common=decide(A,Y,r,lookup)
    assert prefix==r["prefix_affine"] and common==r["panel_affine"]
    o=dict(schema="p05-d9-after80-shared-panel-audit-v1",parent=V.L.digest(f),
           selected=r["manifest_indices"],scope="20 cubic + 3 vector + 34 completed hooks",
           coefficients=57,old_kernel=42,rows=len(A)+len(lookup),
           rank=common["rank"],augmented_rank=common["augmented_rank"],minor=common["minor"],
           new_kernel=common["free_dimensions"],source_in_span=common["source_in_span"])
    if common["source_in_span"]:
        o.update(exact_witness=common["exact_coefficients"],residuals=common["all_residuals"])
    else:
        o.update(dual=common["dual"],dual_source=common["dual_value"],covered_hook_ids=ids)
    output.write_text(json.dumps(o,indent=2)+"\n")
    print(json.dumps({k:v for k,v in o.items() if k not in ("exact_witness","residuals","dual","covered_hook_ids")},indent=2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--indices",type=int,nargs="+",default=list(SELECTED))
    p.add_argument("--sealed-high",type=Path,default=Path("/tmp/p05-d9-hook-panel-unread-130001"))
    p.add_argument("--cubic-cache",type=Path,default=Path("/tmp/p05-d9-hook-panel-130001/cubic/right-cache"))
    p.add_argument("--hook-cache",type=Path,default=Path("/tmp/p05-d9-hook-panel-130001/right-cache"))
    p.add_argument("--audit",type=Path)
    a=p.parse_args();q=a.work.resolve()
    if a.audit:
        audit(q,a.audit);return
    ix=a.indices
    assert 1<=len(ix)<=6 and ix[0]==41 and ix==sorted(set(ix))
    q.mkdir(exist_ok=True)
    lock=(q/"lock").open("w");fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    L.START=START;N.START=START
    root,words,A,Y,x,ids,old,manifest,last=data()
    assert ix[-1]<len(manifest)
    f=q/"receipt.json";g=q/"candidate.json";sf=q/"source.json"
    r=L.load(f) if f.exists() else dict(schema="p05-d9-fixed-panel-after80-v1",
        parent=PARENT,parent_audit=PARENT_AUDIT,panel_parent=LAST_PANEL,manifest=L.MF,
        manifest_indices=ix,prefix_hook_ids=ids,old_kernel_dimension=42,source=[],
        radical_groups=[manifest[i]["radical_group"] for i in ix],
        selection="include manifest 41 and diversify radical group and inner/outer active support",
        cache_imports=dict(cubic=inherit_cache(a.cubic_cache,q/"cubic/right-cache"),
                           hook=inherit_cache(a.hook_cache,q/"right-cache")))
    assert r["parent"]==PARENT and r["manifest_indices"]==ix
    r.pop("blocker",None)
    def save():C.save(f,r,START)
    save()
    w=[tuple(manifest[i]["word"]) for i in ix]
    reader=C.O.O.Reader()
    if g.exists():
        c=L.load(g);assert c["indices"]==ix and c["words"]==list(map(list,w))
    else:
        try:
            cub,cp=K.cubic_reads(root,q/"cubic",ix,w)
            hook=PanelHook(root,q,old,last,a.sealed_high)
            hs,hp=hook.read(ix,w,ids)
            vec=[V0.vec(reader,v) for v in w]
        except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
            r["blocker"]=dict(stage="full candidate panel",error=repr(e));save();return
        cols=[L.stringify(list(a)+list(b)+list(c)) for a,b,c in zip(cub,vec,zip(*hs,strict=True),strict=True)]
        c=dict(schema="p05-d9-after80-full-candidate-panel-v1",indices=ix,words=w,coordinates=57,
            cubic=cp,vector=[L.stringify(v) for v in vec],hook=hp,complete_rows=cols)
        C.save(g,c,START)
    r["candidate_digest"]=V.L.digest(g)
    # Candidate-only classification before binding the literal source.
    k=K.solve_affine(A+[list(map(L.g,a)) for a in c["complete_rows"]],Y+[Z]*len(ix))
    r["candidate_only_coefficient_rank"]=k["rank"]
    r["candidate_only_new_pivot_rows"]=[i for i in k["pivot_rows"] if i>=len(A)]
    if sf.exists():
        r["source"]=L.load(sf)
        assert [p["manifest_index"] for p in r["source"]]==ix[:len(r["source"])]
    save()
    for i,word,row in zip(ix[len(r["source"]):],w[len(r["source"]):],
                          c["complete_rows"][len(r["source"]):],strict=True):
        try:
            a0=reader.work
            terms=[reader.read_sparse(z,word) for z in D.paths()]
        except (RuntimeError,AssertionError) as e:
            r["blocker"]=dict(stage="literal source",manifest_index=i,error=repr(e));save();return
        y=T.sumz(terms);pred=L.dot(list(map(L.g,row)),x)
        r["source"].append(dict(manifest_index=i,word=word,orbit_rows=manifest[i]["rows"],
            value=D.stringify(y),source_terms=L.stringify(terms),frozen_prediction=D.stringify(pred),
            frozen_residual=D.stringify(L.sub(y,pred)),source_work=reader.work-a0))
        tmp=sf.with_suffix(".part")
        tmp.write_text(json.dumps(r["source"],indent=2)+"\n");tmp.replace(sf)
        r["source_digest"]=V.L.digest(sf)
        save()
    if sf.exists():r["source_digest"]=V.L.digest(sf)
    R=dict(zip(c["indices"],c["complete_rows"],strict=True))
    r["prefix_affine"],r["panel_affine"]=decide(A,Y,r,R)
    assert r["panel_affine"]["rank"]==r["candidate_only_coefficient_rank"]
    save()


if __name__=="__main__":
    START=monotonic()
    main()
