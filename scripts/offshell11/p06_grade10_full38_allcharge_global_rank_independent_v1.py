#!/usr/bin/env python3
"""Independent sparse-binary lookup and modular witness audit for full Fhat."""

import hashlib
import json
import mmap
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "docs/11d-offshell-work/P06"
RUN = D / "curvature-fourform-grade10-full38-allcharge-v2"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def rank_mod(rows, p):
    a = [[v % p for v in row] for row in rows]
    r = 0
    n = len(a[0])
    for c in range(n):
        k = next((i for i in range(r,len(a)) if a[i][c]),None)
        if k is None: continue
        a[k],a[r]=a[r],a[k]
        inv=pow(a[r][c],-1,p)
        a[r]=[(x*inv)%p for x in a[r]]
        for i in range(r+1,len(a)):
            if a[i][c]:
                q=a[i][c]
                a[i]=[(x-q*y)%p for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r


def lookup(blob, key, count):
    lo,hi=0,count
    while lo<hi:
        mid=(lo+hi)//2
        cell=struct.unpack_from("<I",blob,20+12*mid)[0]
        if cell<key:lo=mid+1
        else:hi=mid
    if lo==count:return 0
    cell,value=struct.unpack_from("<Iq",blob,20+12*lo)
    assert cell>=key
    return value if cell==key else 0


producer_path=D/"actual-image-curvature-fourform-grade10-full38-allcharge-global-rank-preflight-v1.json"
assert sha(producer_path)=="b659bc005f281ba7f3614123e616f1e956062746db3c6093c658c484ea8bb82c"
producer=json.loads(producer_path.read_text());assert producer["passed"]
gpu_path=D/"actual-image-curvature-fourform-grade10-full38-allcharge-gpu-run-v2.json"
assert sha(gpu_path)=="c92097f7820e1be29e31c7446d3f41c6cf575fb5272e16d99c5fe30dc5fe0cc6"
gpu=json.loads(gpu_path.read_text());assert gpu["passed"]
manifest_path=D/"actual-image-curvature-fourform-grade10-full38-source-manifest.json"
assert sha(manifest_path)=="1c4f616d2a8adcfb00a8ddc73112375a59e91674ab303813498c60b3a83e07b2"
assert sha(D/"actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json")==gpu["manifest_sha256"]
manifest=json.loads(manifest_path.read_text());assert len(manifest["ordered_columns"])==38
for p,h in producer["input_sha256"].items():assert sha(ROOT/p)==h
keys=[row[0] for row in producer["full38_image_witness_rows"]]
assert len(keys)==len(set(keys))==38
assert all(0<=key<1639960 for key in keys)
matrix=[[0]*38 for _ in range(38)]
records=0
for c,entry in enumerate(gpu["columns"]):
    assert entry["index"]==c
    assert entry["formal_degree"]==manifest["ordered_columns"][c]["formal_degree"]
    assert entry["normal_bin_sha256"]==entry["replay_bin_sha256"]
    path=RUN/f"column{c:02d}-normal.bin"
    assert sha(path)==entry["normal_bin_sha256"]==producer["normal_binary_sha256"][path.name]
    with path.open("rb") as stream:
        with mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as blob:
            assert blob[:8]==b"P06GAV1\0"
            universe, degree, count=struct.unpack_from("<III",blob,8)
            assert universe==1639960 and degree==entry["formal_degree"]
            assert count==entry["image_nonzero"]
            offset=16
            channel_counts=[]
            for channel in range(4):
                n=struct.unpack_from("<I",blob,offset)[0]
                offset+=4+12*n
                channel_counts.append(n)
            assert offset==len(blob)
            assert channel_counts[0]==count
            assert struct.unpack_from("<I",blob,20)[0]<struct.unpack_from("<I",blob,20+12*(count-1))[0]
            for r,key in enumerate(keys):matrix[r][c]=lookup(blob,key,count)
            # Independent sparse-order spot checks in the on-disk ABI.
            for i in range(0,count-1,max(1,count//97)):
                a=struct.unpack_from("<I",blob,20+12*i)[0]
                b=struct.unpack_from("<I",blob,20+12*(i+1))[0]
                assert a<b
            records+=count
    print(c,flush=True)
assert matrix==[row[1:] for row in producer["full38_image_witness_rows"]]
ranks={str(p):rank_mod(matrix,p) for p in (65521,65519,1000003,1000033,2147483647)}
assert all(r==38 for r in ranks.values())
assert {p:ranks[p] for p in producer["modular_ranks"]}==producer["modular_ranks"]
result={
    "schema":"p06-grade10-full38-allcharge-global-rank-independent-v1",
    "passed":True,
    "scope":"Independent hash-checked parsing of all 38 unfiltered all-charge sparse Fhat columns, exact 38-by-38 witness-key matrix equality and five-prime full rank. Thus the homogeneous grade-ten intrinsic full-charge Fhat source map is injective on the complete 38D source domain at normalized nonnull p=z. No null-selector, common-A-prime solution, or parent-class verdict.",
    "sparse_columns":38,"sparse_records":records,"witness_keys":keys,
    "modular_ranks":ranks,"producer_sha256":sha(producer_path),"gpu_run_sha256":sha(gpu_path),
    "manifest_sha256":sha(manifest_path),
}
out=D/"actual-image-curvature-fourform-grade10-full38-allcharge-global-rank-independent-v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
