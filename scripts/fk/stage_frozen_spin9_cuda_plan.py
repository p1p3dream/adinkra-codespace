#!/usr/bin/env python3
"""Serialize the exact sparse extremal action and optionally make a CPU reference."""
import argparse
import hashlib
import json
from pathlib import Path
import struct

import numpy as np

from frozen_g25_highest_packets import Packets
from frozen_spin9_extremal import POS,RHO,SIM,coroot
from verify_descendant_prolongation_certificate import sha


def write_plan(Q,w,m,n,path):
    p=Q.p;assert p==257
    graphs=[];memo={}
    def graph(w,j,r):
        key=w,j,r
        if key in memo:return memo[key]
        at,src,dst,edges=Q.transition(w,j,r)
        if not dst:return at,0xffffffff,False
        if edges is None:
            off=np.zeros(dst+1,dtype='<u4')
            reads=np.empty(0,dtype='<u4')
            coef=np.empty(0,dtype='<u2')
        else:
            cols,rows,vals,g=edges
            off=np.zeros(dst+1,dtype='<u4')
            off[rows+1]=np.diff(g)
            np.cumsum(off,out=off)
            reads=np.asarray(cols,dtype='<u4')
            coef=np.asarray(vals,dtype='<u2')
            assert int(off[-1])==len(cols)==len(coef)
        e=struct.pack('<3I',src,dst,len(reads))+off.tobytes()+reads.tobytes()+coef.tobytes()
        k=len(graphs)
        graphs.append(e);memo[key]=(at,k,bool(len(reads)))
        return memo[key]
    seq=[]
    for j in reversed(range(len(POS))):
        a=POS[j]
        shift=coroot(w,a)+coroot(RHO,a);den=1
        at=w;i=0
        group=[]
        while True:
            i+=1
            at,up,has=graph(at,j,0)
            if not has:break
            den=den*i*(shift+i)%p; assert den
            q=at
            down=[]
            for k in range(i):
                q,dn,_=graph(q,j,1)
                assert dn!=0xffffffff
                down.append(dn)
            assert q==w
            group.extend((up,i,(-1)**i*pow(den,-1,p)%p,*down))
        seq.extend((i-1,*group))
    checks=[graph(w,POS.index(a),0)[1] for a in SIM]
    with path.open('wb') as f:
        f.write(b'FKHWCS01')
        f.write(struct.pack('<4I',m,n,len(graphs),len(POS)))
        for v in graphs:f.write(v)
        for v in (seq,[len(checks),*checks]):f.write(struct.pack(f'<{len(v)}I',*v))
    return len(graphs)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('fixture',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--weight',nargs=4,type=int,default=(6,4,2,0))
    a.add_argument('--cols',type=int,default=65)
    a.add_argument('--raw',type=Path)
    z=a.parse_args()
    z.out.mkdir(parents=True,exist_ok=True)
    Q=Packets(json.loads(z.fixture.read_bytes()),257,16)
    w=tuple(z.weight);m=len(Q.coords(w));n=z.cols
    if z.raw:
        A=np.load(z.raw)
        assert A.shape[0]==m and A.dtype==np.dtype('<u2')
        n=A.shape[1]
    else:
        A=np.random.default_rng(492731).integers(0,257,size=(m,n),dtype=np.uint16)
    A.tofile(z.out/'input.bin')
    c=write_plan(Q,w,m,n,z.out/'plan.bin')
    B=Q.project(w,A).astype('<u2')
    B.tofile(z.out/'expected.bin')
    out={'weight':w,'rows':m,'columns':n,'graphs':c,'fixture_sha256':sha(z.fixture)}
    out.update({p.stem+'_sha256':sha(p) for p in z.out.glob('*.bin')})
    (z.out/'metadata.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)


if __name__=='__main__':
    main()
