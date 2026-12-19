#!/usr/bin/env python3
"""Independent exact sparse-row audit of nine grade12 geometric columns."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
RUN=P06/"curvature-fourform-grade12-geometric-stream-v1"


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def scan_rank(columns:list[list[dict[int,int]]], channels:tuple[int,...], width:int)->tuple[int,int]:
    prime=2147483647
    pivots=[]
    basis=[]
    count=0
    for channel in channels:
        cells=set().union(*(col[channel].keys() for col in columns))
        for cell in cells:
            count+=1
            row=[col[channel].get(cell,0)%prime for col in columns]
            for pivot, normalized in zip(pivots,basis):
                v=row[pivot]
                if v:row=[(x-v*y)%prime for x,y in zip(row,normalized)]
            pivot=next((i for i,v in enumerate(row) if v),None)
            if pivot is not None:
                inv=pow(row[pivot],-1,prime)
                pivots.append(pivot)
                basis.append([(x*inv)%prime for x in row])
    return len(basis),count


def main()->None:
    path=P06/"actual-image-curvature-fourform-grade12-geometric-stream-rank.json"
    d=json.loads(path.read_text())
    assert d["passed"] and not d["complete_grade12"] and d["source_family_dimension"]==29
    names=d["ordered_columns"]
    assert len(names)==9 and len(set(names))==9
    degree={f"q{q}-theta{12+2*q}-{'00100' if q%2 else '00010'}":32-(12+2*q) for q in range(1,10)}
    assert set(names)==set(degree)
    manifest=P06/"actual-image-curvature-fourform-grade12-geometric-manifest.json"
    cyclic=P06/"actual-image-curvature-fourform-grade12-geometric-cyclic-independent-audit.json"
    assert sha(manifest)==d['manifest_sha256'] and sha(cyclic)==d['cyclic_audit_sha256']
    assert json.loads(manifest.read_text())['passed'] and json.loads(cyclic.read_text())['passed']
    columns=[]
    for name in names:
        p=RUN/f"{name}.bin"
        assert sha(p)==d["modes"][name]["primary_sha256"]
        columns.append(parse(p,degree[name]))
        for mode in ("replay","memcheck","synccheck"):
            assert sha(RUN/f"{name}-{mode}.bin")==sha(p)
        assert sha(RUN/f"{name}-mutation.bin")!=sha(p)
    results={}
    for branch,op in (("plus",1),("minus",2)):
        saved=d["branches"][branch]
        vectors=saved["integer_kernel_basis"]
        assert len(vectors)==6 and all(len(v)==9 for v in vectors)
        assert rank_mod(vectors)==6
        witness=[x["row"] for x in saved["constraint_witnesses"]]
        assert rank_mod(witness)==3
        count=0
        for channel in (op,3):
            cells=set().union(*(col[channel].keys() for col in columns))
            for cell in cells:
                row=[col[channel].get(cell,0) for col in columns]
                assert all(sum(x*y for x,y in zip(row,v))==0 for v in vectors)
                count+=1
        assert count==saved["constraint_rows_checked"]==60612
        joint_rank,joint_count=scan_rank(columns,(op,3,0),9)
        assert joint_rank==saved["constraint_plus_image_rank"]==5
        assert joint_count==saved["constraint_plus_image_rows_checked"]==61160
        assert saved["image_rank_on_constraint_kernel"]==2
        results[branch]={"constraint_rank":3,"kernel_dimension":6,"constraint_rows":count,
                         "joint_rank_mod_2147483647":joint_rank,"joint_rows":joint_count}
    out=P06/"actual-image-curvature-fourform-grade12-geometric-stream-independent-audit.json"
    receipt={"schema":"p06-grade12-geometric-stream-independent-audit-v1","passed":True,
             "input_sha256":{str(x.relative_to(ROOT)):sha(x) for x in (path,manifest,cyclic)},
             "geometric_columns":9,"full_source_family_dimension":29,"branches":results,
             "scope":"Nine geometric regular-G4 longitudinal120 columns only. Independent sparse parser, all-row exact kernel residuals and modular joint rank. Twenty nongeometric channels, null selector and full-grade classification remain open."}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))

if __name__=="__main__":main()
