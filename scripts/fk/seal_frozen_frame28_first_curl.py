#!/usr/bin/env python3
"""Seal the first momentum curl rank and its independent target Rees replay."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

from seal_frozen_frame28_top_rarita import exact_minor


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    o=p.parse_args().out
    stage=json.loads((o/"stage.json").read_bytes())
    target=json.loads((o/"first-momentum-target.json").read_bytes())
    matrix=o/"first-curvature-rank.bin"
    assert digest(matrix)==stage["matrix_sha256"]
    logs=(o/"gpu-input.sha256").read_text().splitlines()
    assert logs[0].split()[0]==stage["matrix_sha256"]
    root=Path(__file__).resolve().parents[2]
    assert logs[1].split()[0]==digest(root/"cuda/fk_primitive_batched_rank.cu")
    ranks=[list(map(int,row.split())) for row in (o/"ranks.txt").read_text().splitlines()]
    assert [v[0] for v in ranks]==[1073741719,1073741723,1073741783]
    assert all(v[1:]==stage["expected_ranks"] for v in ranks)
    raw=matrix.read_bytes()
    assert raw[:8]==b"FKPRMR01"
    n,cnt=struct.unpack_from("<II",raw,8)
    assert n==len(stage["rank_job_order"])==5
    cells=np.frombuffer(raw,dtype="<i4",offset=16+12*n)
    assert len(cells)==cnt
    results={}
    for i,label in enumerate(stage["rank_job_order"]):
        off,rows,cols=struct.unpack_from("<III",raw,16+12*i)
        a=cells[off:off+rows*cols].reshape(rows,cols)
        results[label]=exact_minor(a,ranks[-1][0])
        assert results[label]["rank"]==stage["expected_ranks"][i]
    assert target["input_sha256"]["cl"]==stage["input_sha256"]["clifford"]
    assert target["input_sha256"]["n"]==stage["input_sha256"]["null_fixture"]
    assert target["input_sha256"]["ex"]==stage["input_sha256"]["null_exact"]
    assert target["target_top_physical_fermion_dimensions"]==128
    assert len(target["verified_states"])==4
    out=dict(schema="11d-frozen-high-frame-first-curl-and-target-closure-v1",
        stage_sha256=digest(o/"stage.json"),first_order_target_sha256=digest(o/"first-momentum-target.json"),
        gpu_log_sha256=digest(o/"ranks.txt"),gpu_ranks=ranks,exact_minors=results,
        projected_ordinary_null_euler_kernel_dimension=144,
        null_gamma_traceless_pure_gradient_dimension=16,
        nonzero_first_null_curvature_dimension=128,
        actual_source_first_order_curled_equations_verified=True,
        actual_source_zeroth_order_uncurled_equations_verified=True,
        independent_target_first_order_rees_extension=True,
        first_order_literal_source_uncurled_correction_still_required=True)
    (o/"sealed.json").write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
    print({k:(v["rank"],v["determinant"]) for k,v in results.items()})


if __name__=="__main__":
    main()
