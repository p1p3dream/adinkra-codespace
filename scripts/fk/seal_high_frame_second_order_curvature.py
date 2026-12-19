#!/usr/bin/env python3
"""Verify the exact square minor proving t^2 curvature existence at fixed S0."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from stage_frozen_frame28_top_rarita import digest


def matrix(path,meta):
    f=path/"exact-source-column-csc.npz"
    assert digest(f)==meta["exact_sparse_bytes_sha256"]
    with np.load(f) as store:
        data,rows,offsets,divs=[store[k] for k in ("data","rows","starts","divisors")]
    assert len(data)==len(rows)==meta["nnz"]==offsets[-1]
    assert len(divs)+1==len(offsets)==meta["nsource"]+1
    return data,rows,offsets,divs


def check_spinor_overlap(directory,out,meta,st,cs):
    old=directory/"H26-real-block-sample"
    prev=json.loads((old/"matrix.json").read_bytes())
    preqs=json.loads((old/"requests.json").read_bytes())
    raw=old/"metric-null-v30.i64"
    assert digest(raw)==prev["exact_coefficient_matrix_sha256"]
    before=np.fromfile(raw,dtype="<i8").reshape(prev["columns"],prev["rows"])
    d0=json.loads((old/"column-divisors.json").read_bytes())
    assert prev["rows"]==1080
    assert [(0xffffffff^w,a,s) for w,a,s in prev["target_rows"]]==[
        tuple(x) for x in sorted(meta["targets"][:1080],key=lambda k:(0xffffffff^k[0],k[1],k[2]))]
    new_row={tuple(k):i for i,k in enumerate(meta["targets"][:1080])}
    reorder=[new_row[0xffffffff^w,a,s] for w,a,s in prev["target_rows"]]
    packets={json.dumps(x,separators=(",",":")):i for i,x in enumerate(st["packets"])}
    checked=0
    data,rows,starts,divs=cs
    for j,p in enumerate(preqs["packets"]):
        i=packets[json.dumps(p,separators=(",",":"))]
        a,b=starts[i:i+2]
        d=np.zeros(meta["nrows"],dtype="<i8")
        d[rows[a:b]]=data[a:b]*divs[i]
        assert np.array_equal(d[reorder],before[j]*d0[j]),(i,j)
        checked+=len(reorder)
    return checked


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("minor_binary",type=Path)
    p.add_argument("--threads",type=int,default=6)
    a=p.parse_args()
    d,o=a.directory,a.out
    f=o/"matrix.json"
    m=json.loads(f.read_bytes())
    assert m["nrows"]==4020
    stf=o/"stage.json"
    st=json.loads(stf.read_bytes())
    assert digest(stf)==m["source_sha256"]
    assert digest(o/"symbols.i64")==m["gpu_bank_sha256"]
    assert digest(o/"exact-rhs.json")==m["exact_rhs_sha256"]
    cs=matrix(o,m)
    replay=o/"independent-symbol-replay.json"
    rr=json.loads(replay.read_bytes())
    assert rr["different_cells"]==0 and rr["cells"]==11*st["request_count"]
    assert st["target_sha256"]==digest(d/"second-order/required-H26-A29.json")
    target=d/"second-order/required-H26-A29.json"
    tr=json.loads(target.read_bytes())
    assert tr["exact_reinsertion"] and tr["order_two_rarita_euler_zero_for_forced_v30"]
    bosons=d/"second-order/ordinary-bosonic-head-Euler.json"
    bb=json.loads(bosons.read_bytes())
    assert bb["exact_Einstein_and_Maxwell_zero"]
    assert bb["intrinsic_source_head_sha256"]==tr["intrinsic_first_order_sha256"]
    overlap=check_spinor_overlap(d,o,m,st,cs)
    data,rows,starts,_=cs
    ranks={}
    for prime in (257,509):
        pfile=o/f"rank-plain-{prime}.txt"
        aug=o/f"rank-aug-{prime}.txt"
        rec,ids=[json.loads(line) for line in pfile.read_text().splitlines()]
        rec_aug,_=[json.loads(line) for line in aug.read_text().splitlines()]
        assert len(ids)==len(set(ids))==rec["rank"]==rec_aug["rank"]==rec["rows"]==4020
        assert rec["prime"]==prime and rec_aug["prime"]==prime
        assert rec["columns"]==m["nsource"] and rec_aug["columns"]==m["nsource"]+1
        with tempfile.TemporaryFile() as t:
            for i in ids:
                v=np.zeros(m["nrows"],dtype="<i8")
                j,k=starts[i:i+2]
                v[rows[j:k]]=data[j:k]
                t.write(v.tobytes())
            t.seek(0)
            x=int(subprocess.check_output(
                [a.minor_binary,str(m["nrows"]),str(prime),str(a.threads)],stdin=t))
        assert 0<x<prime
        ranks[prime]=dict(det=x,pivot_ids=ids,plain_rank_sha256=digest(pfile),aug_rank_sha256=digest(aug))
        print(f"Independent determinant mod {prime}: {x}",flush=True)
    result=dict(schema="11d-literal-fixed-head-order-two-curvature-existence-v1",
                rank_proofs=ranks,exact_sparse_bytes_sha256=m["exact_sparse_bytes_sha256"],
                independent_symbol_replay_sha256=digest(replay),raw_symbol_cells_replayed=rr["cells"],
                earlier_spinor_integer_cell_overlap=overlap,exact_matrix_sha256=digest(f),
                target_sha256=digest(target),bosonic_Euler_sha256=digest(bosons),
                explicit_second_order_curvature_first_source_correction_archived=False,
                all_curvature_descendant_rows_through_t_squared_solvable_at_fixed_S0=True,
                ordinary_Einstein_Maxwell_Rarita_zero_through_t_squared=True,
                original_uncurled_gravity_laws_solvable_through_t_only=True,
                scope=("At fixed S0 over the null t^3 jet, a rational S1 exists for the two "
                       "uncurled laws through order t, the curled laws and unchanged matter "
                       "descendant through t^2, and ordinary Euler through t^2. Full uncurled "
                       "order t^2, a polynomial off-shell F, and independent K are not shown."))
    (o/"second-order-curvature-existence-sealed.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
