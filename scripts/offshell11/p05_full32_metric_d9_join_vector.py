#!/usr/bin/env python3
"""Exact vector+cubic membership on the 61 frozen D9 rows."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json

import p05_full32_metric_d9_cubic_collocation as L

C,D,V,T,W,X,Z=L.C,L.D,L.V,L.T,L.W,L.X,L.Z
COLL="e9fee28bfb2f2ad53a55ce48ff517eb0cca65b07450b3fb8f370b212d811cfaa"


def frozen():
    root=D.S.D.R.DIR
    f=root/"p05_full32_metric_d9_cubic_collocation-20261203.json"
    a=root/(L.PREFIX+"-audit.json")
    assert V.L.digest(f)==COLL and V.L.digest(a)==L.AUDIT
    col=L.load(f);A=L.load(a)
    words,Y,F,piv,Qr,fit,miss=C.data()
    cubic=[list(map(L.g,r)) for r in zip(*A["cubic_42_columns"],strict=True)]
    assert col["ids"]==A["cubic_copy_ids"] and len(words)==len(cubic)==42
    for j,r in enumerate(col["rows"],3):
        assert r["index"]==j and r["row_id"]==42+j
        words.append(tuple(r["word"]));Y.append(L.g(r["source"]))
        cubic.append(list(map(L.g,r["candidate"])))
    assert len(words)==61 and col["rows"][-1]["index"]==21
    return words,Y,[r[1:4] for r in F],cubic,col


def vec(r,word):
    q=W.mask(word);h=t=Z
    for j,s in ((16,W.ONE),(18,W.II)):
        assert not q&(1<<j)
        m=q|(1<<j)
        sg=(-1)**((q&((1<<j)-1)).bit_count())
        h=W.add(h,W.sm(sg,W.mul(s,r.h(m,0))))
        t=W.add(t,W.sm(sg,W.mul(s,r.trace(m,0))))
    return [r.p03[1].get(q,Z),h,W.sm(L.Q(1,23),W.add(W.sm(-2,h),t))]


def audit(receipt,output):
    words,Y,old,cubic,col=frozen()
    r=L.load(receipt)
    assert r["cubic_parent"]==COLL and r["cubic_frozen42"]==L.AUDIT
    assert r["words"]==list(map(list,words)) and r["indices"]==[1,2,3]
    v=[list(map(L.g,c)) for c in r["vector_columns"]]
    assert [list(c) for c in zip(*(a[:42] for a in v),strict=True)]==old
    for i,n in enumerate(r["fresh"],42):
        assert n["word"]==list(words[i]) and n["row"]==i+3 and n["manifest"]==i-39
        assert [a[i] for a in v]==list(map(L.g,n["value"]))
    allc=[list(c) for c in zip(*cubic,strict=True)]+v
    basis=r["joint"]["pivot_columns"]
    piv=r["joint_pivot_rows"]
    mat=[allc[i] for i in basis]
    m=X.membership(mat,Y)
    assert m["det"]==r["joint_minor"] and m["pivot_rows"]==piv
    assert m["rank"]==m["augmented_rank"]==12 and m["source_in_span"]
    a=list(map(L.g,r["joint"]["exact_coefficients"]))
    assert [L.dot(row,a) for row in zip(*allc,strict=True)]==Y
    rel=[]
    for column in allc:
        s=X.membership([[c[j] for j in piv] for c in mat],[column[j] for j in piv])
        t=list(map(L.g,s["exact_combination_on_pivot_rows"]))
        assert [L.dot(row,t) for row in zip(*mat,strict=True)]==column
        rel.append(L.stringify(t))
    idmap={i:i for i in range(42)}|{i+42:i+39 for i in range(3,22)}
    dh={idmap[t["row"]]:L.g(t["value"]) for t in col["dual"]["terms"]}
    dot=lambda c:L.dot(list(dh.values()),[c[j] for j in dh])
    assert [dot(c) for c in allc[:20]]==[Z]*20
    reads=[dot(c) for c in v]
    assert L.stringify(reads)==r["pure_cubic_dual_on_vectors"]
    assert L.dot(reads,a[20:])==dot(Y)==L.g(col["dual"]["source_value"])
    z=dict(schema="p05-d9-vector-cubic-61-audit-v1",parent=V.L.digest(receipt),
           common_witness=r["joint"]["exact_coefficients"],rank=12,augmented_rank=12,
           minor=r["joint_minor"],pivot_rows=piv,pivot_columns=basis,all_column_relations=rel,
           source_residuals=m["all_row_residuals"],dual_vector_pairings=L.stringify(reads),
           normalized_dual_source=D.stringify(dot(Y)))
    output.write_text(json.dumps(z,indent=2)+"\n")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--audit",type=Path,help="audit the completed receipt without evaluating rows")
    a=p.parse_args()
    if a.audit:
        audit(a.work/"receipt.json",a.audit)
        return
    t=monotonic()
    a.work.mkdir(exist_ok=True)
    receipt=a.work/"receipt.json"
    words,Y,old,cubic,col=frozen()
    out=L.load(receipt) if receipt.exists() else dict(schema="p05-d9-vector-cubic-61-v1",
        cubic_parent=COLL,cubic_frozen42=L.AUDIT,indices=[1,2,3],fresh=[],inherited=len(old))
    assert out["cubic_parent"]==COLL and out["cubic_frozen42"]==L.AUDIT
    start=42+len(out["fresh"])
    if start<61:r=T.Reads()
    for i in range(start,61):
        w=words[i]
        out["fresh"].append(dict(row=42+i-39,manifest=i-39,word=w,value=L.stringify(vec(r,w))))
        C.save(receipt,out,t)
    vect=old+[list(map(L.g,v["value"])) for v in out["fresh"]]
    assert len(vect)==61
    source=list(map(L.g,[x["value"] for x in col["dual"]["terms"]]))
    mapid={i:i for i in range(42)}|{42+i:39+i for i in range(3,22)}
    support=[mapid[x["row"]] for x in col["dual"]["terms"]]
    assert L.dot(source,[Y[i] for i in support])==L.g(col["dual"]["source_value"])
    reads=[L.dot(source,[vect[i][j] for i in support]) for j in range(3)]
    matrix=[a+b for a,b in zip(cubic,vect,strict=True)]
    result=T.linear(matrix,Y,list(range(61)))
    rs=result["pivot_columns"]
    cert=X.membership([[r[j] for r in matrix] for j in rs],Y)
    assert cert["source_in_span"]==result["source_in_span"]
    if result["source_in_span"]:
        assert cert["all_row_residuals"]==L.stringify([Z]*61)
    out.update(words=words,vector_columns=[L.stringify(v) for v in zip(*vect)],
               pure_cubic_dual_on_vectors=L.stringify(reads),joint=result,joint_minor=cert["det"],
               joint_pivot_rows=cert["pivot_rows"])
    C.save(receipt,out,t)
    print(json.dumps(dict(pure_cubic_dual_on_vectors=out["pure_cubic_dual_on_vectors"],
                          joint=result,joint_minor=out["joint_minor"],seconds=out["seconds"]),indent=2))


if __name__=="__main__":
    main()
