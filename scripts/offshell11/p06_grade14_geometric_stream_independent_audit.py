#!/usr/bin/env python3
"""Separate sparse parser and modular all-row replay for grade14 calibration."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
RUN=BASE/"curvature-fourform-grade14-geometric-stream-v1"
MANIFEST=BASE/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
RANK=BASE/"actual-image-curvature-fourform-grade14-geometric-stream-rank.json"


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(path:Path,degree:int):
    blob=path.read_bytes()
    assert blob[:8]==b"P06GAV1\0"
    cells,d=struct.unpack_from("<II",blob,8)
    assert cells==1639960 and d==degree
    pos=16;out=[]
    for _ in range(4):
        n=struct.unpack_from("<I",blob,pos)[0];pos+=4
        channel={}
        for _ in range(n):
            cell,val=struct.unpack_from("<Iq",blob,pos);pos+=12
            assert val and cell<cells and cell not in channel
            channel[cell]=val
        out.append(channel)
    assert pos==len(blob)
    return out


def rank_mod(rows,prime=2147483647):
    a=[[x%prime for x in row] for row in rows]
    if not a:return 0
    rank=0
    for col in range(len(a[0])):
        pivot=next((j for j in range(rank,len(a)) if a[j][col]),None)
        if pivot is None:continue
        a[rank],a[pivot]=a[pivot],a[rank]
        inv=pow(a[rank][col],-1,prime)
        a[rank]=[(x*inv)%prime for x in a[rank]]
        for j in range(rank+1,len(a)):
            if a[j][col]:
                factor=a[j][col]
                a[j]=[(x-factor*y)%prime for x,y in zip(a[j],a[rank])]
        rank+=1
    return rank


def main()->None:
    manifest=json.loads(MANIFEST.read_text())
    saved=json.loads(RANK.read_text())
    assert saved["passed"] and saved["manifest_sha256"]==sha(MANIFEST)
    entries=manifest["geometric_calibration_columns"]
    assert len(entries)==8
    cols=[]
    for e in entries:
        name=e["name"]
        primary=RUN/f"{name}.bin"
        assert sha(primary)==saved["modes"][name]["primary_sha256"]
        cols.append(parse(primary,e["formal_degree"]))
        for mode in ("replay","memcheck","synccheck"):
            assert sha(RUN/f"{name}-{mode}.bin")==sha(primary)
            assert sha(RUN/f"{name}-{mode}.json")==sha(RUN/f"{name}.json")
            if mode in ("memcheck","synccheck"):
                assert (RUN/f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
        assert sha(RUN/f"{name}-mutation.bin")!=sha(primary)
    results={}
    for branch,op in (("plus",1),("minus",2)):
        b=saved["branches"][branch]
        kernel=b["integer_kernel_basis"]
        assert len(kernel)==5 and rank_mod(kernel)==5
        assert rank_mod([w["row"] for w in b["constraint_witnesses"]])==3
        count=0
        for channel in (op,3):
            cells=set().union(*(col[channel] for col in cols))
            for cell in cells:
                row=[col[channel].get(cell,0) for col in cols]
                assert all(sum(x*y for x,y in zip(row,v))==0 for v in kernel)
                count+=1
        assert count==b["constraint_rows_checked"]==60612
        joint=[w["row"] for w in b["constraint_witnesses"]+b["image_witnesses"]]
        assert rank_mod(joint)==5==b["constraint_plus_image_rank"]
        results[branch]={"constraint_rows_replayed":count,"rank":3,
                         "kernel":5,"joint_rank_lower":5,"image_on_kernel":2}
    out=BASE/"actual-image-curvature-fourform-grade14-geometric-stream-independent-audit.json"
    report={"schema":"p06-grade14-geometric-stream-independent-audit-v1",
            "passed":True,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (MANIFEST,RANK)},
            "branches":results,
            "scope":"Independent sparse parser, all-row kernel replay and modular rank witnesses for only eight geometric grade14 columns. Twelve non-geometric channels and the null selector remain open."}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__=="__main__":main()
