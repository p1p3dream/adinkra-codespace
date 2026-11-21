#!/usr/bin/env python3
"""Compare exact CPU and resident CUDA compact solves on a planted root RHS."""

import argparse
import json
from pathlib import Path
import struct
import subprocess
import time

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_sparse_rhs_replay import multiply, readv, writev


def run(factor, replay, resident, out, trials):
    assert 1<=trials<=8
    out.mkdir(parents=True,exist_ok=True)
    d=load(factor/'peel.json')
    j=load(factor/'compact-factor-build.json')
    p=d['prime']; assert p==j['prime']==257
    m,n=d['rows'],d['columns']
    c,r=j['columns'],j['rank_lower_bound']
    assert c==d['tail_columns'] and j['source_rows']==d['tail_rows']
    original=factor/'original.coo'
    x=np.random.default_rng(1113021).integers(0,p,size=(n,2),dtype=np.uint16)
    y=multiply(original,m,x,p)
    rhs=out/'root-rhs.bin'; writev(rhs,p,y)
    piv=out/'piv-rhs.bin';tail=out/'tail-rhs.bin';sketch=out/'sketch-rhs.bin'
    zeros=out/'zero-free.bin';writev(zeros,p,np.zeros((c-r,2),dtype=np.uint16))

    def call(*a):
        return json.loads(subprocess.check_output([str(replay.resolve()),*map(str,a)]))

    forward=call('forward',factor/'rhs.trace',rhs,piv,tail)
    call('sketch',j['sketch_rows'],j['seed'],tail,sketch)
    compact=factor/'compact.factor'
    cr=out/'cpu-tail.bin'
    gr=out/'cuda-tail.bin'
    cpu=[];gpu=[]
    t0=time.monotonic()
    with subprocess.Popen([str(resident.resolve()),str(compact.resolve())],text=True,
                          stdin=subprocess.PIPE,stdout=subprocess.PIPE) as gpu_server:
        ready=json.loads(gpu_server.stdout.readline())
        assert ready['resident_ready'] and ready['prime']==p
        setup=time.monotonic()-t0
        for k in range(trials):
            def cpu_leg():
                t=time.monotonic()
                report=call('compact',compact,sketch,zeros,cr)
                assert report['rhs_width']==2 and report['pivots']==r
                cpu.append(time.monotonic()-t)
            def gpu_leg():
                t=time.monotonic()
                gpu_server.stdin.write(f'{sketch.resolve()} {gr.resolve()}\n')
                gpu_server.stdin.flush()
                report=json.loads(gpu_server.stdout.readline())
                assert report['rank']==r
                gpu.append(dict(**report,protocol_wall_seconds=time.monotonic()-t))
            for leg in ((cpu_leg,gpu_leg) if k%2==0 else (gpu_leg,cpu_leg)):
                leg()
            assert sh(cr)==sh(gr)
        gpu_server.stdin.close()
        assert gpu_server.wait()==0
    tail=readv(gr)[1]
    plan=factor/'basis.plan'
    with plan.open('rb') as f:
        magic,pv,nv,s,cv=struct.unpack('<8sIIII',f.read(24))
        assert (magic,pv,nv,cv)==(b'FKPEEL01',p,n,c)
    writev(out/'free.bin',p,np.vstack((tail,np.zeros((n-s-c,2),dtype=np.uint16))))
    solution=out/'recovered.bin'
    call('backward',plan,piv,out/'free.bin',solution)
    assert np.array_equal(multiply(original,m,readv(solution)[1],p),y)
    put(out/'resident-control.json',dict(prime=p,root_rows=m,root_unknowns=n,compact_width=c,
        compact_rank=r,compact_panel_count=j.get('panels'),lanes=2,
        cpu_per_call_wall_seconds=cpu,gpu_warm_trials=gpu,gpu_setup_wall_seconds=setup,
        byte_identical_compact_solution=True,full_original_rows_verified=True,
        scope='Current CPU executable reloads the factor per call. GPU reuses an authenticated resident factor.',
        signed_root_rhs_sha256=sh(rhs),factor_sha256=sh(compact),gpu_tail_sha256=sh(gr),
        planted_forward=forward))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key in ('factor','replay','resident','out'):
        a.add_argument(key,type=Path)
    a.add_argument('--trials',type=int,default=3)
    run(**vars(a.parse_args()))
