#!/usr/bin/env python3
"""Read complete corrected fused groups without following unfinished states."""
import argparse
import gzip
import hashlib
import json
import struct
from pathlib import Path

ROWS=25344
PROFILE="adynkra-11d-second-momentum-gpu-p3-primal-fx-v1-one-seed-axis-retained"
REPORT="adynkra-11d-second-momentum-p3-production-run-v2"


def load(path):
    if path.suffix==".gz":
        with gzip.open(path,"rt") as h:
            return json.load(h)
    return json.loads(path.read_text())


def row_digest(prime, ordinal, payload):
    tag=REPORT.encode()+b"\0embedded-p2-rows-v1\0"
    return hashlib.sha256(tag+struct.pack("<IQQ",prime,ordinal,ROWS)+payload).hexdigest()


def collect(manifest, completed, prime):
    assert manifest["row_schema_version"]==PROFILE
    eligible={r["group_index"]:r["global_ordinals"] for r in manifest["jobs"] if r["prime"]==prime}
    assert len(eligible)==44
    out={}
    for checkpoint,reports in completed:
        assert checkpoint["manifest_sha256"]==manifest["manifest_sha256"]
        assert checkpoint["state"]=="artifact_published"
        g=checkpoint["group_index"]
        pr=next(r for r in reports if r["prime"]==prime)
        st=next(r for r in checkpoint["primes"] if r["prime"]==prime)
        assert pr["manifest_sha256"]==manifest["manifest_sha256"] and pr["passed"]
        assert st["job"]["group_index"]==pr["job"]["group_index"]==g
        assert st["next_word_ordinal"]==st["total_words"]==pr["total_words"]==pr["completed_words"]
        assert st["p2_batches_folded"]==pr["p2_batches_folded"]>0
        for ordinal,rows,sha in zip(eligible[g],st["p2_rows"],pr["p2_rows_sha256"],strict=True):
            assert ordinal not in out and len(rows)==ROWS
            assert all(0<=r["real"]<prime and 0<=r["imaginary"]<prime for r in rows)
            packed=struct.pack(f"<{2*ROWS}I",*(v for r in rows for v in (r["real"],r["imaginary"])))
            assert row_digest(prime,ordinal,packed)==sha
            out[ordinal]=packed
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path,help="corrected remote production root or compact local canary")
    parser.add_argument("prime",type=int)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    if (args.root/"manifest.json").exists():
        manifest=load(args.root/"manifest.json")
        completed=[(load(args.root/"checkpoint.json.gz"),load(args.root/"reports.json"))]
    else:
        manifest=load(args.root/"p3-production-manifest.json")
        statuses=sorted((args.root/"jobs").glob("p3-g*-mp012/status.json"))
        completed=[]
        for s in statuses:
            state=load(s)
            if state["state"]=="succeeded":
                completed.append((load(s.with_name("checkpoint.json")),state["result"]))
    results=collect(manifest,completed,args.prime)
    assert results
    ids=sorted(results)
    with args.output.open("wb") as f:
        f.write(struct.pack("<3I",args.prime,ROWS,len(ids)))
        f.write(struct.pack(f"<{len(ids)}I",*ids))
        for i in range(ROWS):
            f.write(b"".join(results[j][8*i:8*i+8] for j in ids))
    print(json.dumps({"columns":ids,"rows":ROWS,"prime":args.prime,"sha256":
                      hashlib.sha256(args.output.read_bytes()).hexdigest()},sort_keys=True))


if __name__=="__main__":
    main()
