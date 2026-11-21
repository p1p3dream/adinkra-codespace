#!/usr/bin/env python3
"""Authenticate and solve staged large timelike Cartan blocks on Stonkbot."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def gpu(A,p,host,remote):
    m,n=A.shape
    if not m or not n:
        return {'rank':0,'rows':m,'columns':n,'prime':p}
    raw=np.asfortranarray(A,dtype='<u2').tobytes(order='F')
    h=hashlib.sha256(raw).hexdigest()
    cmd=(f"cd {shlex.quote(remote)} && f=$(mktemp ./timelike.XXXXXXXX) && "
         "trap 'rm -f -- \"$f\"' EXIT && gzip -dc > \"$f\" && sha256sum \"$f\" && "
         f'./gpu_rank{p} {m} {n} "$f"')
    run=subprocess.run(['ssh','-o','BatchMode=yes',host,cmd],input=gzip.compress(raw,compresslevel=1),
                       capture_output=True,check=True,timeout=1200)
    digest,line=run.stdout.decode().splitlines()
    assert digest.split()[0]==h
    out=json.loads(line)
    assert (out['rows'],out['columns'],out['prime'])==(m,n,p)
    return {**out,'transmitted_column_major_sha256':h}


def gpu_bank(f,m,n,p,host,remote):
    raw=f.read_bytes()
    assert raw[:8]==b'FKTMCO01'
    h=hashlib.sha256(raw).hexdigest()
    cmd=(f"cd {shlex.quote(remote)} && f=$(mktemp ./timelike-bank.XXXXXXXX) && "
         "trap 'rm -f -- \"$f\"' EXIT && gzip -dc > \"$f\" && sha256sum \"$f\" && "
         f'./gpu_bank_rank{p} {m} {n} "$f"')
    run=subprocess.run(['ssh','-o','BatchMode=yes',host,cmd],input=gzip.compress(raw,compresslevel=1),
                       capture_output=True,check=True,timeout=1200)
    digest,line=run.stdout.decode().splitlines()
    assert digest.split()[0]==h
    out=json.loads(line)
    assert (out['rows'],out['columns'],out['prime'])==(m,n,p)
    return {**out,'authenticated_device_bank_sha256':h}


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for key in ('plan','stage257','files257','stage509','files509','output'):
        a.add_argument(key,type=Path)
    a.add_argument('--count',type=int,required=True)
    a.add_argument('--host',default='brandon@stonkbot')
    a.add_argument('--remote',default='/tmp/fk-g27-gpu-rank-20261119')
    a.add_argument('--deadline',default=3600,type=int)
    a.add_argument('--check-metric',action='store_true')
    a.add_argument('--resume',action='store_true')
    a.add_argument('--bank',action='store_true')
    z=a.parse_args()
    assert not (z.bank and z.check_metric)
    plan={tuple(q['doubled_weight']):q for q in json.loads(z.plan.read_bytes())['blocks']}
    done={}
    if z.resume and z.output.exists():
        A=json.loads(z.output.read_bytes())
        assert A['plan_sha256']==sha(z.plan) and A['primes']==[257,509]
        done={tuple(q['doubled_weight']):q for q in A['blocks']}
    stop=time.monotonic()+z.deadline
    while len(done)<z.count:
        if time.monotonic()>stop:raise TimeoutError(len(done))
        if not z.stage257.exists() or not z.stage509.exists():
            time.sleep(2)
            continue
        X,Y=(json.loads(f.read_bytes()) for f in (z.stage257,z.stage509))
        assert X['inputs']==Y['inputs'] and (X['prime'],Y['prime'])==(257,509)
        assert all(A.get('scale_bank_uses_typed_metric_normalization') for A in (X,Y))
        U,V=({tuple(q['doubled_weight']):q for q in A['blocks']} for A in (X,Y))
        seen=False
        for w,x in U.items():
            if w in done or w not in V:continue
            y=V[w];q=plan[w]
            m,n,h=(q[k] for k in ('rows','columns','metric_rows'))
            result=[];metric=[]
            for rec,home,p in ((x,z.files257,257),(y,z.files509,509)):
                assert (rec['rows'],rec['columns'],rec['metric_rows'])==(m,n,h)
                f=home/rec['bank_wire' if z.bank else 'file']
                assert rec['all_nonzero_Cartan_outputs_resolved'] and sha(f)==rec['bank_sha256' if z.bank else 'sha256']
                if z.bank:
                    result.append(gpu_bank(f,m,n,p,z.host,z.remote))
                    continue
                A=np.memmap(f,dtype='<u2',mode='r',shape=(m,n))
                result.append(gpu(A,p,z.host,z.remote))
                if z.check_metric:
                    M=gpu(A[:h],p,z.host,z.remote)
                    assert M['rank']==q['exact_metric_rank']
                    metric.append(M)
            r=max(q['rank'] for q in result)
            assert q['exact_metric_rank']<=r<=q['joint_rank_upper_bound'],(w,r,q,result)
            tag='bank_sha256' if z.bank else 'sha256'
            done[w]={**q,'source_stage_matrix_sha256':[x[tag],y[tag]],'GPU_stages_operator_bank':z.bank,
                     'joint_rank_by_prime':[s['rank'] for s in result],
                     'conditioned_A3_rank_lower_bound':r-q['exact_metric_rank'],'GPU_joint':result,
                     'GPU_metric':metric,'joint_rank_exact_against_base_cap':r==q['joint_rank_upper_bound']}
            publish(z.output,{'schema':'11d-frozen-timelike-large-Cartan-GPU-ranks-v1','plan_sha256':sha(z.plan),
                             'literal_plan_inputs':X['inputs'],'scale_bank_uses_typed_metric_normalization':True,
                             'primes':[257,509],'blocks':list(done.values())})
            print(w,m,n,[s['rank'] for s in result],q['joint_rank_upper_bound'],flush=True)
            seen=True
        if not seen:time.sleep(2)


if __name__=='__main__':
    main()
