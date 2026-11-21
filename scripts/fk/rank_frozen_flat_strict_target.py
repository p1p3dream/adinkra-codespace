#!/usr/bin/env python3
"""Field rank certificates for staged integer root-plus-trace matrices."""

import argparse
import json
from pathlib import Path
import subprocess
import time

from reduce_frozen_flat_signed_coo import run as reduce
from run_frozen_flat_top_leading import put, sh


def gpu_headroom(required):
    while min(map(int, subprocess.check_output(
            ['nvidia-smi','--query-gpu=memory.free','--format=csv,noheader,nounits'],
            text=True).splitlines())) < required:
        time.sleep(12)


def run(layout, compiler, work, prime, tail):
    def read(p):
        return json.loads(p.read_bytes())

    compiler=compiler.resolve(strict=True)
    packets=read(layout)['packets']
    assert packets and all(p['signed_entries'] for p in packets)
    work.mkdir(parents=True,exist_ok=True)
    cases=[]
    for p in packets:
        j=p['ordinal']
        name=f'sector-{j:02}'
        state=work/(name+'.json')
        source=layout.parent/p['signed_file']
        assert sh(source)==p['signed_sha256']
        if state.is_file():
            receipt=read(state)
            assert receipt['signed_sha256']==p['signed_sha256'] and receipt['prime']==prime
            cases.append(receipt)
            continue
        coo, compact = [work/(name+x) for x in ('.coo','.tail')]
        reduce(source,prime,coo)
        sparse=json.loads(subprocess.check_output([compiler/'peel',str(p['rows']),
            str(p['columns']),coo,str(tail),compact]))
        assert sparse['rows']==p['rows'] and sparse['columns']==p['columns'] and sparse['prime']==prime
        m,n=sparse['tail_rows'],sparse['tail_columns']
        rest=p['columns']-sparse['sparse_rank']
        assert 0<=n<=rest and n<=tail
        sketches=[]
        if n:
            bins=n+128
            # Dense workspace includes the sketch, elimination panel staging
            # and headroom for existing canonical users on the board.
            gpu_headroom(max(3000,(n*bins*9)//2**20+1600))
            for seed in (709825,826913):
                sample=json.loads(subprocess.check_output([compiler/'sketch',str(m),str(n),
                    compact,str(bins),str(seed),str(n)]))
                assert sample['prime']==prime and sample['source_rows']==m and sample['columns']==n
                sketches.append(sample)
                if sample['rank_lower_bound']==n:
                    break
        rank=sparse['sparse_rank']+max((s['rank_lower_bound'] for s in sketches),default=0)
        receipt=dict(ordinal=j,highest_weight=p['highest_weight'],rows=p['rows'],columns=p['columns'],
                     signed_sha256=p['signed_sha256'],prime=prime,reduced_sha256=sh(coo),
                     sparse_tail_sha256=sh(compact),rank_lower_bound=rank,sparse_elimination=sparse,
                     device_sketches=sketches,strict_kernel_zero=rank==p['columns'])
        put(state,receipt)
        print(j,rank,p['columns'],flush=True)
        coo.unlink()
        compact.unlink()
        cases.append(receipt)
    put(work/'rank-summary.json',dict(schema='11d-strict-flat-target-combined-rank-certificate-v1',
        layout_sha256=sh(layout),prime=prime,peel_sha256=sh(compiler/'peel'),
        CUDA_sketch_sha256=sh(compiler/'sketch'),cases=cases,
        all_tested_strict_kernels_zero=all(x['strict_kernel_zero'] for x in cases)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('layout','compiler','work'):
        p.add_argument(k,type=Path)
    p.add_argument('--prime',type=int,default=257)
    p.add_argument('--tail',type=int,default=12000)
    run(**vars(p.parse_args()))
