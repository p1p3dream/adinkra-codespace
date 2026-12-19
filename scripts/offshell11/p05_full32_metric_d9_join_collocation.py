#!/usr/bin/env python3
"""Continue the complete joined vector+cubic image after the sealed 61 rows."""
from argparse import ArgumentParser
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from time import monotonic

import p05_full32_metric_d9_cubic_collocation as L
import p05_full32_metric_d9_join_vector as J

C,D,V,T,W,X,Z=L.C,L.D,L.V,L.T,L.W,L.X,L.Z
WIDTH,CEILING,BATCH=23,15,6
JOIN="fdc958e4e136119339fffccd8899a4758aeb829bc7bb0ef91fdd315aec25af34"
JOIN_AUDIT="d1faea7f15f6164ce0e2021188e8f9b89ff9c2d3885358e6fff51c19aafdecd5"
JP="p05_full32_metric_d9_vector_cubic_join-20261203"


def getdata():
    root=D.S.D.R.DIR
    f,g=root/(JP+".json"),root/(JP+"-audit.json")
    assert V.L.digest(f)==JOIN and V.L.digest(g)==JOIN_AUDIT
    joined=L.load(f);audit=L.load(g)
    words,Y,_,cubic,col=J.frozen()
    v=[list(map(L.g,c)) for c in zip(*joined["vector_columns"],strict=True)]
    rows=[a+b for a,b in zip(cubic,v,strict=True)]
    a=list(map(L.g,joined["joint"]["exact_coefficients"]))
    assert len(rows)==len(Y)==61 and len(a)==WIDTH
    assert [L.dot(row,a) for row in rows]==Y
    assert audit["rank"]==audit["augmented_rank"]==len(joined["joint_pivot_rows"])==12
    mm=gzip.decompress((root/"p05_full32_metric_d9_remaining_orbits-20261203-manifest.json.gz").read_bytes())
    assert sha256(mm).hexdigest()==L.MF
    manifest=json.loads(mm)["remaining"]
    candidates={}
    for B in col["candidate_batches"]:
        for k,w,b in zip(B["indices"],B["words"],B["candidate"],strict=True):
            if k>=22:
                assert w==manifest[k]["word"] and k not in candidates
                candidates[k]=list(map(L.g,b))
    assert list(candidates)==list(range(22,27))
    return root,joined,col,words,rows,Y,a,manifest,candidates


def affine(rows,piv,pc,Y,lift):
    """Full 23-dimensional coefficient chart, with no kernel suppressed."""
    H=[[rows[i][j] for i in piv] for j in pc]
    u=L.express(H,[L.sub(Y[i],L.dot(rows[i],lift)) for i in piv])
    x=lift.copy()
    for j,a in zip(pc,u,strict=True):x[j]=W.add(x[j],a)
    ker=[]
    for j in range(WIDTH):
        if j in pc:continue
        v=[Z]*WIDTH;v[j]=(1,0)
        for k,a in zip(pc,L.express(H,[W.neg(rows[i][j]) for i in piv]),strict=True):
            v[k]=a
        ker.append(L.stringify(v))
    assert all(L.dot(rows[i],x)==Y[i] for i in piv)
    return dict(particular=L.stringify(x),kernel=ker,free_columns=WIDTH-len(pc),
                remaining_image_rank_ceiling=CEILING-len(pc))


def audit(receipt,candidates_root,output):
    root,J0,col,words,rows,Y,lift,manifest,reuse=getdata()
    r=L.load(receipt)
    assert (r["joined"],r["joined_audit"],r["cubic_parent"],r["manifest"])==(JOIN,JOIN_AUDIT,J.COLL,L.MF)
    assert r["prefix_affine_directions"]==11
    seen={}
    for b in r["candidate_batches"]:
        if b["reused_cubic_parent"]:
            assert b["indices"]==list(reuse)
            assert b["cubic"]==[L.stringify(reuse[k]) for k in b["indices"]]
        else:
            full={}
            for note in b["cubic_stages"]:
                f=candidates_root/note["file"]
                assert V.L.digest(f)==note["sha256"]
                c=L.load(f)
                assert c["indices"]==b["indices"] and c["words"]==b["words"]
                assert c["ids"]==[col["ids"][int(k)] for k in c["columns"]]
                assert not set(full)&{int(k) for k in c["columns"]}
                full.update({int(k):x["full"] for k,x in c["columns"].items()})
            assert sorted(full)==list(range(20))
            assert b["cubic"]==list(map(list,zip(*(full[i] for i in range(20)),strict=True)))
        for i,w,c,v in zip(b["indices"],b["words"],b["cubic"],b["vector"],strict=True):
            assert manifest[i]["word"]==w and i not in seen
            seen[i]=c+v
    for i,row in enumerate(r["rows"],22):
        assert row["index"]==i and row["row_id"]==len(rows)
        assert row["word"]==manifest[i]["word"] and row["orbit_rows"]==manifest[i]["rows"]
        assert seen[i]==row["candidate"]
        rows.append(list(map(L.g,row["candidate"])));Y.append(L.g(row["source"]))
        assert len(row["source_terms"])==sum(1 for _ in D.paths())
        assert T.sumz(map(L.g,row["source_terms"]))==Y[-1]
    cert=T.linear(rows,Y,list(range(len(rows))))
    assert cert["rank"]==r["rank"] and r["rank"]<=CEILING
    piv=r["pivot_rows"];pc=r["pivot_columns"]
    minor=X.membership([[rows[i][j] for i in piv] for j in pc],[Z]*len(piv))["det"]
    info=dict(schema="p05-d9-joined-collocation-audit-v1",parent=V.L.digest(receipt),
        rows=len(rows),rank=cert["rank"],augmented_rank=cert["augmented_rank"],minor=minor,
        pivot_rows=piv,pivot_columns=pc,candidate_indices=sorted(seen),
        physical_source_indices=list(range(22,r["next_manifest"])))
    phi=r["affine_before_stop"] if r.get("dual") else r["compatible_affine"]
    n=len(rows)-int(bool(r.get("dual")))
    x=list(map(L.g,phi["particular"]))
    assert [L.dot(row,x) for row in rows[:n]]==Y[:n]
    ker=[list(map(L.g,x)) for x in phi["kernel"]]
    assert X.membership(ker,[Z]*WIDTH)["rank"]==len(ker)==WIDTH-r["rank"]
    assert all(L.dot(rows[i],q)==Z for i in range(n) for q in ker)
    info["remaining_affine_directions"]=len(ker)
    if "dual" in r:
        d=r["dual"];ids=[s["row"] for s in d["terms"]];v=[L.g(s["value"]) for s in d["terms"]]
        assert len(set(ids))==len(ids) and not cert["source_in_span"]
        zeros=[L.dot(v,[rows[i][j] for i in ids]) for j in range(WIDTH)]
        assert zeros==[Z]*WIDTH
        q=L.dot(v,[Y[i] for i in ids]);assert q==L.g(d["source_value"]) and q!=Z
        info.update(dual=d,zero_per_domain_coordinate=L.stringify(zeros))
    else:
        assert cert["source_in_span"]
    output.write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info,indent=2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--batches",type=int,default=1)
    p.add_argument("--audit",type=Path)
    p.add_argument("--candidate-root",type=Path)
    a=p.parse_args()
    a.work=a.work.resolve()
    file=a.work/"receipt.json"
    if a.audit:
        audit(file,a.candidate_root or a.work,a.audit)
        return
    assert 1<=a.batches<=8
    t=monotonic();L.START=t
    a.work.mkdir(exist_ok=True)
    lock=(a.work/"lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    root,J0,col,words,rows,Y,lift,manifest,reuse=getdata()
    initp=J0["joint_pivot_rows"];initc=J0["joint"]["pivot_columns"]
    assert len(initp)==len(initc)==12
    out=L.load(file) if file.exists() else dict(schema="p05-d9-joined-vector-cubic-collocation-v1",
        joined=JOIN,joined_audit=JOIN_AUDIT,cubic_parent=J.COLL,manifest=L.MF,dimension=WIDTH,
        global_image_ceiling=CEILING,prefix_affine_directions=WIDTH-len(initp),next_manifest=22,
        rows=[],candidate_batches=[],initial_pivot_rows=initp,initial_pivot_columns=initc)
    assert out["joined"]==JOIN and out["joined_audit"]==JOIN_AUDIT
    if out.get("dual"):return
    piv,pc=initp.copy(),initc.copy()
    for row in out["rows"]:
        assert row["row_id"]==len(rows)
        rows.append(list(map(L.g,row["candidate"])));Y.append(L.g(row["source"]))
        if row["pivot_column"] is not None:
            piv.append(row["row_id"]);pc.append(row["pivot_column"])
    reader=C.O.O.Reader()
    engine=None
    out.pop("blocker",None)

    def save():
        out["pivot_rows"]=piv
        out["pivot_columns"]=pc
        out["rank"]=len(pc)
        out["physical_source_work_current_process"]=reader.work
        C.save(file,out,t)

    save()
    for _ in range(a.batches):
        i0=out["next_manifest"]
        if i0==len(manifest):break
        b=next((b for b in out["candidate_batches"] if i0 in b["indices"]),None)
        if b is None:
            archived=i0 in reuse
            ii=list(range(i0,27 if archived else min(i0+BATCH,len(manifest))))
            w=[tuple(manifest[i]["word"]) for i in ii]
            try:
                if archived:
                    data=[reuse[i] for i in ii];proof=[]
                else:
                    if engine is None:engine=L.Evaluator(root,a.work,list(map(tuple,col["ids"])))
                    data,proof=engine.read(ii,w)
                vec=[J.vec(reader,v) for v in w]
            except (RuntimeError,subprocess.CalledProcessError,AssertionError) as e:
                out["blocker"]=dict(stage="candidate",next_manifest=i0,error=repr(e));save();return
            b=dict(indices=ii,words=w,reused_cubic_parent=archived,cubic=[L.stringify(c) for c in data],
                   cubic_stages=proof,vector=[L.stringify(c) for c in vec])
            out["candidate_batches"].append(b);save()
        for i,w,c,v in zip(b["indices"],b["words"],b["cubic"],b["vector"],strict=True):
            if i<i0:continue
            row=list(map(L.g,c+v))
            u,res=L.thaw([rows[j] for j in piv],pc,row)
            k=next((j for j,b in enumerate(res) if b!=Z),None)
            assert k is None or (k not in pc and len(pc)<CEILING)
            try:
                work=reader.work
                terms=[reader.read_sparse(path,tuple(w)) for path in D.paths()]
                y=T.sumz(terms)
            except (RuntimeError,AssertionError) as e:
                out["blocker"]=dict(stage="source",next_manifest=i,source_work=reader.work,error=repr(e))
                save();return
            rem=L.sub(y,L.dot(u,[Y[j] for j in piv]))
            j0=len(rows)
            record=dict(index=i,row_id=j0,word=w,orbit_rows=manifest[i]["rows"],candidate=L.stringify(row),
                previous_pivots=piv.copy(),elimination=L.stringify(u),pivot_column=k,
                pivot_coefficient=D.stringify(res[k]) if k is not None else None,
                source=D.stringify(y),source_terms=L.stringify(terms),source_residual=D.stringify(rem),
                source_work=reader.work-work)
            rows.append(row);Y.append(y)
            out["rows"].append(record)
            out["next_manifest"]=i+1
            if k is None and rem!=Z:
                dual=[(j0,(1,0))]+[(j,W.neg(x)) for j,x in zip(piv,u,strict=True) if x!=Z]
                assert [L.dot([x for _,x in dual],[rows[i][j] for i,_ in dual]) for j in range(WIDTH)]==[Z]*WIDTH
                assert L.dot([x for _,x in dual],[Y[i] for i,_ in dual])==rem
                out["dual"]=dict(terms=[dict(row=i,value=D.stringify(x)) for i,x in dual],
                    source_value=D.stringify(rem),kills_all23=True,scope="vector plus pure symmetric-cubic D9")
                out["affine_before_stop"]=affine(rows,piv,pc,Y,lift)
                out.pop("compatible_affine",None)
                save()
                return
            if k is not None:piv.append(j0);pc.append(k)
            save()
    out["compatible_affine"]=affine(rows,piv,pc,Y,lift)
    x=list(map(L.g,out["compatible_affine"]["particular"]))
    assert [L.dot(row,x) for row in rows]==Y
    if out["next_manifest"]==len(manifest):out["completed_fixed_slice"]=True
    save()


if __name__=="__main__":
    main()
