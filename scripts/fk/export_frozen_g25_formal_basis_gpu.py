#!/usr/bin/env python3
"""Export the exact top-conditioned column image from GPU row-echelon form."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

import numpy as np
from run_g27_cartan_stonkbot import publish


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('manifest','source','basis','output'):p.add_argument(k,type=Path)
    p.add_argument('--host',default='brandon@stonkbot')
    p.add_argument('--directory',default='/tmp/fk-g27-gpu-rank-20261119')
    a=p.parse_args()
    s=json.loads(a.manifest.read_bytes())
    prime=s['prime']; assert prime==257
    a.basis.mkdir(parents=True,exist_ok=True)
    X=[]
    for x in s['blocks']:
        w=tuple(x['doubled_weight']); t=w[1]
        m,n=x['projection_rows'],x['source_columns']
        pre=x['head_rows']
        A=np.load(a.source/('w-'+'_'.join(map(str,w))+'.npy'),mmap_mode='r')
        assert A.shape==(m,n) and A.dtype==np.dtype('<u2') and A.flags.c_contiguous
        body=memoryview(A)
        raw_sha=hashlib.sha256(body).hexdigest()
        assert raw_sha==x['residue_matrix_sha256']
        wd=shlex.quote(a.directory)
        cmd=(f'cd {wd} && inp=$(mktemp ./defect-in.XXXXXXXX) && bas=$(mktemp ./defect-out.XXXXXXXX) && '
             "trap 'rm -f -- \"$inp\" \"$bas\"' EXIT && "
             'gzip -dc > "$inp" && sha256sum "$inp" >&2 && '
             f'./gpu_echelon257 {n} {m} "$inp" 1 {pre} "$bas" >&2 && gzip -1c "$bas"')
        y=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10',a.host,cmd],
                         input=gzip.compress(body,compresslevel=1),stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE,check=True,timeout=600)
        lines=y.stderr.decode().splitlines()
        assert lines[0].split()[0]==raw_sha
        stat=json.loads(lines[1])
        assert (stat['rows'],stat['columns'],stat['rank'])==(n,m,3095)
        # Bytes are column-major basis of row combinations in transpose;
        # interpreted with source-major C order this is output x generators.
        rank=stat['rank']-pre
        B=np.frombuffer(gzip.decompress(y.stdout),dtype='<u2').reshape(m-pre,rank)
        assert B.max()<prime
        np.save(a.basis/f'formal-image-{t}.npy',B,allow_pickle=False)
        X.append({'xor':t,'head':pre,'shape':list(B.shape),'input_sha256':raw_sha,
                  'basis_sha256':hashlib.sha256(memoryview(B)).hexdigest(),'gpu':stat})
        publish(a.output,{'schema':'11d-frozen-grade25-head-conditioned-formal-basis-GPU-v1',
                          'prime':prime,'parent_sha256':hashlib.sha256(a.manifest.read_bytes()).hexdigest(),
                          'blocks':X})
        print(t,B.shape,stat['solve_event_seconds'],flush=True)


if __name__=='__main__':
    main()
