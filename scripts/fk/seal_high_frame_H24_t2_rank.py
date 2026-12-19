#!/usr/bin/env python3
"""Independent original-entry minor for the metric-zero H24 boost-five image."""
import argparse
import json
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np

from stage_frozen_frame28_top_rarita import digest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("binary",type=Path)
    p.add_argument("--threads",type=int,default=10)
    a=p.parse_args()
    d=a.directory
    mf=d/"matrix.json"
    m=json.loads(mf.read_bytes())
    f=d/"rank-matrix-exact.npz"
    assert digest(f)==m["rank_matrix_sha256"]
    assert digest(d/"stage.json")==m["stage_sha256"]
    assert digest(d/"h24-quartics.i64")==m["bank_sha256"]
    cf=d/"independent-symbol-replay.json"
    c=json.loads(cf.read_bytes())
    assert c["different_cells"]==0 and c["cells"]*8==(d/"h24-quartics.i64").stat().st_size
    n=m["dimension_rows"]
    assert len(m["target_rows"])==n==16380
    with np.load(f) as z:
        pos,y=(z[k] for k in ("indices","coefficients"))
    assert len(pos)==len(y)==m["nnz"] and np.all(pos[1:]>pos[:-1])
    records={}
    for field in (257,509):
        g=d/f"rank-{field}.txt"
        rec,ids=[json.loads(line) for line in g.read_text().splitlines()]
        assert len(set(ids))==len(ids)==rec["rank"]==n
        assert rec["prime"]==field and rec["rows"]==n and rec["columns"]==m["columns"]
        records[field]=(g,ids)
    prime=257
    g,ids=records[prime]
    spans=np.searchsorted(pos,np.arange(m["columns"]+1,dtype="<u8")*n)
    with tempfile.TemporaryFile() as t:
        rows_type=np.dtype([("i","<u4"),("v","<i8")])
        for col in ids:
            j,k=map(int,spans[col:col+2])
            assert k>j
            z=np.empty(k-j,dtype=rows_type)
            z["i"]=pos[j:k]-col*n
            z["v"]=y[j:k]
            t.write(struct.pack("<I",k-j))
            t.write(z.tobytes())
        t.seek(0)
        print("Checking a 16,380-square original signed minor with independent FLINT elimination.",flush=True)
        value=int(subprocess.check_output([a.binary,str(n),str(prime),str(a.threads),"sparse"],stdin=t))
    assert 0<value<prime
    stamp=dict(schema="11d-exact-H24-fixed-h25-boost-five-spinor-surjectivity-v1",
               exact_normalized_integer_matrix_sha256=digest(f),matrix_metadata_sha256=digest(mf),
               independent_slot_replay_sha256=digest(cf),independent_slot_replay_cells=c["cells"],
               worked_in_fixed_h25_zero_metric_sources=True,
               ranks_from_GPU={p:{"sha256":digest(r),"rank":n} for p,(r,_) in records.items()},
               nonzero_square_minor={"prime":prime,"determinant":value,"rank":n,"selected_columns":ids},
               scope="The complete one-sector boost-five v28 quotient at fixed h25. Not a numerical assertion about other orders or off shell.")
    (d/"H24-v28-surjectivity-sealed.json").write_text(json.dumps(stamp,sort_keys=True,indent=2)+"\n")
    print("Original-entry determinant modulo",prime,":",value,flush=True)


if __name__=="__main__":
    main()
