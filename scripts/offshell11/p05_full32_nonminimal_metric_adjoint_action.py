#!/usr/bin/env python3
"""Prepare and run one new projected-adjoint action preflight; no prior row replay."""
import argparse
import collections
import hashlib
import itertools
import json
from math import factorial
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as A

P=65521
I=24297
WORD=(1,2,3,4,7,14,31)


def monomial(arr, coeff):
    l=tuple(sorted(arr[:3]))
    th=tuple(arr[3:11])
    if len(set(th))!=8:
        return None,0
    flips=sum(t>u for i,t in enumerate(th) for u in th[i+1:])
    return l+tuple(sorted(th))+(arr[11],), coeff*(-1)**flips%P


def direct_first(seed,G,pairs):
    def accum(out,key,c):
        if key is not None and c:
            out[key]=(out[key]+c)%P
    start=collections.Counter()
    for item in seed:
        accum(start,*monomial(item[:-1],item[-1]))
    rs=collections.Counter()
    inv2=pow(2,-1,P)
    for h,j in pairs:
        # Act as first-order derivations twice, separately for each generator.
        mat=G[h]@G[j]
        moves=[(int(np.argmax(abs(row))),int(row[np.argmax(abs(row))])) for row in mat]
        factor=-(I if h==0 else 1)*inv2%P
        def act(pol):
            out=collections.Counter()
            for a,c in pol.items():
                if not c:
                    continue
                for t,i in enumerate(a):
                    u,k=moves[i]
                    b=list(a)
                    b[t]=u
                    accum(out,*monomial(b,c*factor*k))
            return out
        for a,c in act(act(start)).items():
            accum(rs,a,-c)
    def checksum(pol):
        out=[]
        for a,c in pol.items():
            if not c:
                continue
            key=sum(1<<j for j in a[3:11])+sum(v<<(32+5*i) for i,v in enumerate(a[:3]))+(a[-1]<<47)
            out.append((key,c))
        return len(out),sum((k%P)*c for k,c in out)%P,sum((k%(P-2))*c for k,c in out)%P
    return checksum(start),checksum(rs)


def prepare(mode):
    h='h_spinor_1760_physical_join_v1'
    f='device_report.json.basis.bin'
    gd=hashlib.sha256((A.R/h/f).read_bytes()).hexdigest()
    assert gd == A.BINDS[f'{h}/{f}']
    G=A.load(h,16392,(11,32,32),'i1',b'H1760MJ1',f).astype(np.int64)
    C=A.load(h,16392+11264,(32,32),'i1',b'H1760MJ1',f).astype(np.int64)
    for j in range(11):
        assert np.array_equal(G[j].T,(-1 if j==0 else 1)*G[j])
    assert np.array_equal((G[0]@G[0]),-np.eye(32,dtype=int))
    assert np.count_nonzero(G,axis=2).max()==1
    assert not (G[0]-G[1])[:,:16].any()
    CG=C@G
    assert not (CG[:,16,16]-CG[:,18,18]).any()
    assert not (CG[:,16,18]+CG[:,18,16]).any()

    if mode=='relative':
        pairs=[(h,j) for h in (0,1) for j in range(2,11)]
    else:
        pairs=list(itertools.combinations(range(2,11),2))
    data=collections.Counter()
    for h,j in pairs:
        matrix=G[h]@G[j]
        rows=np.argmax(abs(matrix),axis=1)
        for a,b in itertools.product(range(32),repeat=2):
            x,y=int(rows[a]),int(rows[b])
            # Multiplying the time gamma by i turns it into a compact gamma.
            # Two generator factors contribute i^2 for the temporal pairs.
            data[a,b,x,y]+=int(matrix[a,x]*matrix[b,y])*(-1 if h==0 else 1)
    table=sorted((a,b,x,y,n) for (a,b,x,y),n in data.items() if n)
    if mode=='relative':
        # Relative Casimir on the boost-zero space: C11-C9 has no boost-square term.
        # The compact boost rotation S01 has eigenvalue i/2 times sign on labels.
        ba=np.diag(G[0]@G[1])
        assert np.count_nonzero(G[0]@G[1])==32
        assert all((ba[a]+ba[b])==(ba[x]+ba[y]) for a,b,x,y,n in table)

    # Riesz vector for the literal off-diagonal top functional is
    # (lambda16-i lambda18)^4/4! * theta_WORD * spectator16.
    # The pure cone makes it harmonic, including relative to the full ideal:
    # orthogonality follows by evaluation of each ideal representative.
    # q0* applies theta*partial_lambda and hence has the sparse seed below.
    seed=[]
    for count18 in range(4):
        coeff=pow(-I,count18,P)*pow(factorial(count18)*factorial(3-count18),-1,P)%P
        lam=(16,)*(3-count18)+(18,)*count18
        for j,u in ((16,1),(18,-I)):
            # theta_j is on the left; C++ canonicalizes the exterior sign.
            seed.append(lam+(j,)+WORD+(16,coeff*u%P))
    raw=[str(len(table)),*(' '.join(map(str,t)) for t in table),str(len(seed)),
         *(' '.join(map(str,s)) for s in seed)]
    return '\n'.join(raw)+'\n', len(pairs), gd, len(table), direct_first(seed,G,pairs)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--mode', choices=('relative','compact'),default='relative')
    ap.add_argument('--cap',type=int,default=1000000)
    ap.add_argument('--steps',type=int,default=6)
    args=ap.parse_args()
    data,nops,h,rows,checks=prepare(args.mode)
    cpp=Path(__file__).with_suffix('.cpp')
    with tempfile.TemporaryDirectory(prefix='p05_top_adjoint_') as tmp:
        out=Path(tmp)/'apply'
        subprocess.run(['clang++','-O3','-std=c++17',str(cpp),'-o',str(out)],check=True)
        t=time.monotonic()
        r=subprocess.run([str(out),str(args.cap),str(args.steps),str(nops)],
                         input=data,text=True,capture_output=True,check=True)
        secs=time.monotonic()-t
    found=r.stdout.strip().splitlines()
    for idx, expected in enumerate(checks):
        row=found[idx].split()
        assert row[0]==str(idx) and row[2]=='full'
        assert tuple(map(int,(row[1],row[3],row[4])))==expected
    print(json.dumps({
      'schema':'p05-full32-nonminimal-metric-adjoint-action-v1',
      'mode':args.mode,'prime':P,'input_gamma_archive_sha256':h,
      'input_sparse_sha256':hashlib.sha256(data.encode()).hexdigest(),
      'pair_table_rows':rows,'entry_cap':args.cap,'step_cap':args.steps,
      'completed_and_cap_rows':found,
      'direct_derivation_initial_and_first_checksums':checks,
      'scope':'Exact sparse actions on the single literal D* seed before compact averaging and allowed-type projection. Not a projected column, image rank, or dual.',
    },indent=2))
    print(f'action seconds: {secs:.3f}',file=__import__('sys').stderr)


if __name__=='__main__':
    main()
