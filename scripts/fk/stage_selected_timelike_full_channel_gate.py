#!/usr/bin/env python3
"""Pack the four exact little-group coset probes for the resident CUDA rank gate."""
import argparse
from pathlib import Path
import json
import struct
from hashlib import sha256
from math import prod

import numpy as np

from stage_selected_timelike_channel_release import literal,projected,wt_slots


WEIGHTS=((0,0,0,0,0),(2,0,0,0,0),(1,1,1,1,1),(1,1,1,1,-1))
ROOT_WEIGHT=(2,2,0,0,0)
SMALL=(6,6,6,0,0)


def build(fixture,out,p,closed,chirality,keep,joint=False):
    sw,vw,gu,gw,B=literal(fixture)
    ids,F,by,forms,W,possible=wt_slots(sw,vw,chirality,closed)
    opp={a:sw.index(tuple(-x for x in sw[a])) for a in range(32)}
    ops=np.empty((32,3),dtype='<i4')
    for j,a in enumerate(ids):
        ops[a]=(j,1,1)
        ops[opp[a]]=(j,0,int(B[a,opp[a]]))
    out.mkdir(parents=True,exist_ok=True)
    P=projected(sw,vw,gu,gw,keep)
    groups=[(k,) for k in keep]
    if joint:
        assert set((0,1,4))<=set(keep)
        groups += [(4,0),(4,1),(4,0,1)]
    for group in groups:
        label="-".join(map(str,group))
        offs=[0]; terms=[]
        for m in range(2048):
            for a in range(32):
                for u,k in enumerate(group):
                    terms.extend((t+u*512,z%p) for t,z in P.get((k,m,a),()) if z%p)
                offs.append(len(terms))
        max_row=int(np.diff(offs).max(initial=0))
        assert 16*max_row*(p-1)**2<(1<<32)
        bank=out/f'projector-{label}.bin'
        with bank.open('wb') as f:
            f.write(struct.pack('<8s4I',b'FKTRBK01',p,len(offs),len(terms),max_row))
            np.array(offs,dtype='<u4').tofile(f)
            np.array(terms,dtype='<u2').tofile(f)
        print(label,'projector routes',len(terms),flush=True)
    jobs=[]
    for w in (*WEIGHTS,SMALL,ROOT_WEIGHT):
        cols=[(m,j) for m in forms for j in by.get(tuple(x-y for x,y in zip(w,W[m],strict=True)),())]
        n=len(cols);assert n==possible[w] and n
        rows=n+256 if n>64 else n+15
        seed=0x1293467283f199ef+len(jobs)*11123717121+p
        dest=out/f'candidate-{len(jobs)}.bin'
        with dest.open('wb') as f:
            f.write(struct.pack('<8s3IQ',b'FKTRJB01',p,n,rows,seed))
            ops.tofile(f)
            np.asarray(cols,dtype='<u2').tofile(f)
        jobs.append(dict(weight=w,columns=n,sketch_rows=rows,source=dest.name,
                         source_sha256=sha256(dest.read_bytes()).hexdigest(),seed=seed))
    (out/'stage.json').write_text(json.dumps(dict(schema='11d-selected-full-timelike-channel-gate-v1',
          fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),prime=p,closed=closed,
          retained=keep,jobs=jobs,projector_bank_hashes={
              k.name:sha256(k.read_bytes()).hexdigest() for k in sorted(out.glob('projector-*.bin'))}),
          indent=2,sort_keys=True)+'\n')
    print('columns and sketch rows',[(u['columns'],u['sketch_rows']) for u in jobs],flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('fixture',type=Path);a.add_argument('out',type=Path)
    a.add_argument('--p',type=int,choices=(257,509),default=257)
    a.add_argument('--open',action='store_false',dest='closed')
    a.add_argument('--chirality',type=int,choices=(-1,1),default=1)
    a.add_argument('--keep',type=int,nargs='+',choices=(0,1,3,4),default=(3,4))
    a.add_argument('--joint',action='store_true')
    build(**vars(a.parse_args()))
