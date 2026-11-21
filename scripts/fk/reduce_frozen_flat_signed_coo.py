#!/usr/bin/env python3
"""Reduce a signed simple-root staging packet into a named residue field."""
import argparse
import struct
from pathlib import Path

import numpy as np


def run(source,prime,out):
    assert 2 <= prime < 65536 and all(prime%k for k in range(2,int(prime**0.5)+1))
    with source.open('rb') as f:
        magic,m,n,N=struct.unpack('<8sQQQ',f.read(32))
        assert magic==b'FKRSIG01' and m*n<2**48 and N<=m*n
        a=np.fromfile(f,dtype=[('index','<u8'),('coefficient','<i8')])
    i,c=a['index'],a['coefficient']
    assert len(i)==N and i[-1]<m*n and np.all(i[1:]>i[:-1]) and np.all(c)
    r=(c%prime).astype(np.uint64); ok=r!=0
    z=((i[ok]<<16)|r[ok]).astype('<u8')
    with out.open('wb') as f:
        f.write(struct.pack('<8sQ',b'FKRCOO01',len(z)));z.tofile(f)
    print(m,n,len(z),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('prime',type=int);p.add_argument('out',type=Path)
    run(**vars(p.parse_args()))
