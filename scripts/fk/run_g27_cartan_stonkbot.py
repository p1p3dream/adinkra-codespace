#!/usr/bin/env python3
"""Stream exact staged Cartan residues to resident CUDA elimination on Stonkbot."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np


def publish(path, data):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('manifest','stage','output'):
        ap.add_argument(key,type=Path)
    ap.add_argument('--count',type=int,required=True)
    ap.add_argument('--host',default='brandon@stonkbot')
    ap.add_argument('--directory',default='/tmp/fk-g27-gpu-rank-20261119')
    ap.add_argument('--deadline',type=int,default=2400)
    ap.add_argument('--repeats',type=int,default=1)
    args=ap.parse_args()
    done={}
    start=time.monotonic()
    while len(done)<args.count:
        if time.monotonic()-start>args.deadline:
            raise TimeoutError((len(done),args.count))
        try:
            manifest=json.loads(args.manifest.read_text())
        except (FileNotFoundError,json.JSONDecodeError):
            time.sleep(2)
            continue
        p=manifest['prime']
        assert p in (257,509,1021)
        todo=[x for x in manifest['blocks'] if tuple(x['doubled_weight']) not in done]
        if not todo:
            time.sleep(2)
        for x in todo:
            w=tuple(x['doubled_weight'])
            nm='w-'+'_'.join(map(str,w))
            m,n=x['projection_rows'],x['source_columns']
            if x.get('wire_format')=='FKRCOO01':
                raw=(args.stage/(nm+'.coo')).read_bytes()
                assert raw[:8]==b'FKRCOO01'
                assert hashlib.sha256(raw).hexdigest()==x['residue_matrix_sha256']
                runner=f'gpu_sparse_rank{p}'
            else:
                a=np.load(args.stage/(nm+'.npy'),mmap_mode='r')
                assert a.shape==(m,n)
                dtype={'uint16':'<u2','int32':'<i4'}[x.get('residue_dtype','int32')]
                assert a.dtype==np.dtype(dtype) and a.flags.c_contiguous
                assert hashlib.sha256(memoryview(a)).hexdigest()==x['residue_matrix_sha256']
                assert a.min()>=0 and a.max()<p
                raw=a.astype('<u2',order='F').tobytes(order='F')
                runner=f'gpu_rank{p}'
            sha=hashlib.sha256(raw).hexdigest()
            where=shlex.quote(args.directory)
            cmd=(f'cd {where} && f=$(mktemp ./residues.XXXXXXXXXX) && '
                 "trap 'rm -f -- \"$f\"' EXIT && "
                 'gzip -dc > "$f" && sha256sum "$f" && '
                 f'./{runner} {m} {n} "$f" {args.repeats}')
            packed=gzip.compress(raw,compresslevel=1)
            del raw
            y=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10',args.host,cmd],
                             input=packed,stdout=subprocess.PIPE,check=True,timeout=600)
            lines=y.stdout.decode().splitlines()
            assert lines[0].split()[0]==sha
            gpu=[json.loads(s) for s in lines[1:]]
            assert len(gpu)==args.repeats
            assert all((s['rows'],s['columns'],s['prime'],s['rank'])==(m,n,p,gpu[0]['rank']) for s in gpu)
            rk=gpu[0]['rank']
            assert rk<=x['target_rows']
            if x['rank_lower_bound'] is not None:
                assert rk==x['rank_lower_bound'],(w,rk,x['rank_lower_bound'])
            done[w]={**x,'rank_lower_bound':rk,'packed_sha256':sha,'gpu':gpu}
            publish(args.output,{'schema':'11d-frozen-grade27-Cartan-resident-rank-v1','prime':p,
                                 'inputs':manifest['inputs'],'blocks':list(done.values())})
            print(w,rk,x['target_rows'],gpu[0]['solve_event_seconds'],flush=True)


if __name__=='__main__':
    main()
