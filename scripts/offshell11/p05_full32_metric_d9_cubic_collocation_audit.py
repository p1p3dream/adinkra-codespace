#!/usr/bin/env python3
"""Check an image-driven D9 certificate without replaying a source evaluation."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path

import p05_full32_metric_d9_cubic_collocation as L

C,D,V,T,W,X,Z=L.C,L.D,L.V,L.T,L.W,L.X,L.Z


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("receipt",type=Path)
    p.add_argument("candidate",type=Path,help="root of archived candidate batch receipts")
    p.add_argument("output",type=Path)
    z=p.parse_args()
    r=L.load(z.receipt)
    assert (r["audit"],r["manifest"])==(L.AUDIT,L.MF)
    root=D.S.D.R.DIR
    ap=root/(L.PREFIX+"-audit.json")
    assert V.L.digest(ap)==L.AUDIT
    A=L.load(ap)
    ids=A["cubic_copy_ids"]
    assert r["ids"]==ids
    m=gzip.decompress((root/"p05_full32_metric_d9_remaining_orbits-20261203-manifest.json.gz").read_bytes())
    assert sha256(m).hexdigest()==L.MF
    manifest=json.loads(m)["remaining"]
    old=L.C.data()
    rows={i:list(map(L.g,c)) for i,c in enumerate(zip(*A["cubic_42_columns"],strict=True))}
    source=dict(enumerate(old[1]))
    initial=list(map(L.g,r["old_witness"]))
    assert [L.dot(c,initial) for c in rows.values()]==old[1]
    assert len(rows)==42 and len(r["rows"])==r["next_manifest"]-3
    maps={}
    for B in r["candidate_batches"]:
        copies={}
        for meta in B["metadata"]:
            q=z.candidate/meta["file"]
            assert V.L.digest(q)==meta["sha256"]
            b=L.load(q)
            assert b["words"]==B["words"] and b["indices"]==B["indices"]
            assert b["ids"]==[ids[int(i)] for i in b["columns"]]
            assert not {int(i) for i in b["columns"]} & copies.keys()
            copies.update({int(i):v["full"] for i,v in b["columns"].items()})
        assert sorted(copies)==list(range(L.WIDTH))
        assert B["candidate"]==list(map(list,zip(*(copies[i] for i in range(L.WIDTH)),strict=True)))
        for i,w,c in zip(B["indices"],B["words"],B["candidate"],strict=True):
            assert manifest[i]["word"]==w and i not in maps
            maps[i]=c
    for k,V0 in enumerate(r["rows"],3):
        i=V0["row_id"]
        assert V0["index"]==k and i not in rows and V0["candidate"]==maps[k]
        assert V0["word"]==manifest[k]["word"] and V0["orbit_rows"]==manifest[k]["rows"]
        rows[i]=list(map(L.g,V0["candidate"]))
        source[i]=L.g(V0["source"])
    ids0=list(rows)
    dense=[rows[i] for i in ids0]; y=[source[i] for i in ids0]
    e=T.linear(dense,y,list(range(len(dense))))
    assert e["rank"]==r["rank"]
    basis=r["pivot_rows"]
    cols=r["pivot_columns"]
    pivot_minor=X.membership([[rows[i][j] for i in basis] for j in cols],[Z]*len(basis))["det"]
    rst=dict(schema="p05-d9-pure-cubic-collocation-arithmetic-audit-v1",
             parent=V.L.digest(z.receipt),rows=len(rows),computed_rank=e["rank"],
             computed_augmented=e["augmented_rank"],pivot_minor=pivot_minor,candidate_reads=sorted(maps))
    if r.get("dual"):
        d=r["dual"]
        terms={t["row"]:L.g(t["value"]) for t in d["terms"]}
        assert len(terms)==len(d["terms"])
        assert all(L.dot(list(terms.values()),[rows[i][j] for i in terms])==Z for j in range(L.WIDTH))
        v=L.dot(list(terms.values()),[source[i] for i in terms])
        assert v==L.g(d["source_value"]) and v!=Z and not e["source_in_span"]
        rst.update(dual=d, exact_zero_per_domain_copy=L.stringify([Z]*L.WIDTH))
        aff=r["pre_obstruction_affine"]
        checked=[i for i in rows if i!=r["rows"][-1]["row_id"]]
    else:
        assert e["source_in_span"] and r.get("compatible_affine")
        aff=r["compatible_affine"];checked=list(rows)
    x=list(map(L.g,aff["particular"]))
    assert all(L.dot(rows[i],x)==source[i] for i in checked)
    columns=aff["kernel"]
    assert len(columns)==L.WIDTH-r["rank"]
    assert all(L.dot(rows[i],list(map(L.g,v)))==Z for v in columns for i in checked)
    kcols=[list(map(L.g,v)) for v in columns]
    assert X.membership(kcols,[Z]*L.WIDTH)["rank"]==len(columns)
    rst["affine_directions_retained"]=len(columns)
    z.output.write_text(json.dumps(rst,indent=2)+"\n")
    print(json.dumps(rst,indent=2))


if __name__=="__main__":
    main()
