#!/usr/bin/env python3
"""Test resident full sparse CUDA against an authenticated root replay."""

import argparse
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_sparse_rhs_replay import multiply, readv, writev


def run(factor,control,resident,out):
    out.mkdir(parents=True,exist_ok=True)
    c=load(control/'resident-control.json')
    r=load(factor/'compact-factor-build.json')
    src=control/'root-rhs.bin';want=control/'recovered.bin'
    assert c['full_original_rows_verified'] and c['byte_identical_compact_solution']
    assert c['signed_root_rhs_sha256']==sh(src) and c['factor_sha256']==sh(factor/'compact.factor')
    for line in (factor/'wavefront.sha256').read_text().splitlines():
        h,p=line.split(maxsplit=1)
        assert sh(factor/Path(p).name)==h
    wave=factor/'wavefront.bin'
    p,y=readv(src);q,v=readv(want)
    assert p==q==r['prime']==257 and v.shape==(c['root_unknowns'],2)
    tests=[(src,v,y)]
    T=np.asarray([[57,114],[161,93]],dtype=np.int64)
    sent=y.astype(np.int64)@T%p;alt=out/'linear-mix-rhs.bin'
    writev(alt,p,sent)
    tests.append((alt,v.astype(np.int64)@T%p,sent))
    replies=[]
    st=time.monotonic()
    with subprocess.Popen([str(resident.resolve()),str((factor/'compact.factor').resolve()),
                          '--wave',str(wave.resolve()),str(r['seed'])],
                          text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as server:
        ready=json.loads(server.stdout.readline())
        assert ready['resident_ready'] and ready['prime']==p
        setup=time.monotonic()-st
        for i,(inp,expected,expected_rhs) in enumerate(tests):
            name=out/f'cuda-root-solution-{i}.bin'
            t0=time.monotonic()
            server.stdin.write(f'{inp.resolve()} {name.resolve()}\n')
            server.stdin.flush()
            R=json.loads(server.stdout.readline())
            wall=time.monotonic()-t0
            assert R['rank']==r['rank_lower_bound'] and R['wavefront']
            _,a=readv(name)
            assert np.array_equal(a,expected)
            if i==0:assert sh(name)==sh(want)
            assert np.array_equal(multiply(factor/'original.coo',len(y),a,p),expected_rhs)
            replies.append(dict(**R,total_warm_request_seconds=wall,result_sha256=sh(name)))
        server.stdin.close()
        assert server.wait()==0
    put(out/'wavefront-control.json',dict(prime=p,root_rows=len(y),root_unknowns=len(v),
        factor_sha256=c['factor_sha256'],wavefront_sha256=sh(wave),reference_receipt_sha256=sh(control/'resident-control.json'),
        original_result_byte_identical=True,all_original_signed_rows_pass_in_both_tests=True,
        true_warm_replies=replies,setup_wall_seconds=setup))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('factor','control','resident','out'):
        a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
