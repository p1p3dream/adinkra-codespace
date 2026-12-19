#!/usr/bin/env python3
"""Whole null ghost-two bound by a regular Artinian section and two modular ranks."""
import argparse
import array
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb, prod
from pathlib import Path
import random
import re
import shlex
import subprocess
import tempfile

import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import build_quartic_pure_spinor_raw_n8_m3_pivot_rows as pc

H = [1,16,70,112,70,16,1]
ROOT = Path(__file__).resolve().parents[2]
PREMISE = ROOT / 'docs/11d-offshell-work/P05/p05_full32_cartan_null_solution_surplus-20261203.json'
C_RANK = r"""
#include <flint/nmod_mat.h>
#include <stdio.h>
#include <stdint.h>
int main(void) {
  int32_t h[3],a[3];
  if(fread(h,4,3,stdin)!=3)return 1;
  nmod_mat_t M; nmod_mat_init(M,h[0],h[1],h[2]);
  while(fread(a,4,3,stdin)==3){
    if(a[0]<0 || a[0]>=h[0] || a[1]<0 || a[1]>=h[1] || a[2]<=0 || a[2]>=h[2])return 2;
    if(nmod_mat_entry(M,a[0],a[1])!=0)return 3;
    nmod_mat_entry(M,a[0],a[1])=a[2];
  }
  printf("%ld\n",(long)nmod_mat_rank(M)); nmod_mat_clear(M); return 0;
}
"""
def hilbert_check():
    # Both sides are polynomials of degree 15 at all nonnegative integers.
    rho2=(9,7,5,3,1)
    for j in range(16):
        weyl=prod(Fraction(j+r,r) for r in rho2)*prod(
            Fraction(2*j+r+s,r+s) for r,s in combinations(rho2,2))
        assert weyl==sum(h*comb(15+j-a,15) for a,h in enumerate(H))

def quotient(p):
    x=[f'x({i+1})' for i in range(16)]
    rng=random.Random(31171)
    T=[[(i^15^h,rng.randrange(1,1000)) for h in (0,3)] for i in range(16)]
    a=['('+'+'.join(f'{c}*{x[j]}' for j,c in row)+')' for row in T]+x
    q=defaultdict(list)
    for (i,j,r),words in gram.load_gamma().items():
        if r in (1,2):
            for w,c in words.items(): q[w].append(f'{c}*{a[i]}*{a[j]}')
    assert len(q)==66
    # Check the scalar Clifford square on all masks before checking its reduction.
    square=defaultdict(int)
    for u in range(256):
        coeff=defaultdict(int)
        for i in range(16):
            for v,c in pc.g(i,u).items():
                for j in range(16):
                    for w,s in pc.g(j,v).items(): coeff[tuple(sorted((i,j))),w]+=c*s
        assert all(w==u for (_,w),v in coeff.items() if v)
        proj={ij:v for (ij,w),v in coeff.items() if v}
        if u==0:square=proj
        assert proj==square
    quadratic='+'.join(f'{c}*{x[i]}*{x[j]}' for (i,j),c in square.items())
    query=f'ring R={p},(x(1..16)),dp; ideal I='+',\n'.join('+'.join(z) for z in q.values())+';\n'
    query+='ideal G=std(I);print(dim(G));print(hilb(G,2));print(reduce('+quadratic+',G));\n'
    query+="""
int d,i,j; ideal b; poly v;
for(d=1;d<=3;d++){b=kbase(G,d);for(j=1;j<=size(b);j++){print("B "+string(d)+" "+string(j)+" "+string(b[j]));}}
for(d=1;d<=2;d++){b=kbase(G,d);for(j=1;j<=size(b);j++){for(i=1;i<=16;i++){v=reduce(b[j]*var(i),G);print("M "+string(d)+" "+string(j)+" "+string(i)+" "+string(v));}}}
quit;
"""
    out=subprocess.check_output(['Singular','-q'],input=query,text=True).splitlines()
    assert out[:3]==['0',','.join(map(str,H+[0])),'0'],out[:3]
    basis=defaultdict(list); mult={}
    for line in out[3:]:
        s=line.split()
        if s[0]=='B':
            b=basis[int(s[1])]; assert int(s[2])==len(b)+1; b.append(s[3]); continue
        assert s[0]=='M' and len(s)==5
        d,j,i=map(int,s[1:4]); terms={}
        if s[4]!='0':
            for t in re.findall(r'[+-]?[^+-]+',s[4]):
                sign,num,mon=re.fullmatch(r'([+-]?)(?:(\d+)\*)?(x[^+-]*)',t).groups()
                n=basis[d+1].index(mon); assert n not in terms
                terms[n]=int(num or 1)*(-1 if sign=='-' else 1)
        mult[d,j-1,i-1]=terms
    assert [len(basis[d]) for d in (1,2,3)]==H[1:4]
    assert len(mult)==16*sum(H[1:3])
    return T,basis,mult,sha256(query.encode()).hexdigest()

def grade(d,m,u):
    t=0
    for i,e in re.findall(r'x\((\d+)\)(?:\^(\d+))?',m):
        if int(e or 1)%2:t^=int(i)-1
    for j in range(8):
        if (u>>j)&1:t^=j^15
    v=d-u.bit_count(); t^=15*((v//2)%2)
    return min(t,t^3),v%2

def run(p,exe):
    T,B,M,query_hash=quotient(p)
    groups={d:defaultdict(list) for d in B}
    for d in B:
        for j,m in enumerate(B[d]):
            for u in range(256): groups[d][grade(d,m,u)].append((j,u))
    blocks=[]; sums=[]
    for d in (1,2):
        total=0
        assert len(groups[d])==len(groups[d+1])==16
        for key,src in sorted(groups[d].items()):
            dst={v:i for i,v in enumerate(groups[d+1][key])}
            buf=array.array('i',(len(dst),len(src),p));assert buf.itemsize==4
            for n,(j,u) in enumerate(src):
                for i in range(16):
                    for v,c in pc.g(i,u).items():
                        for k,s in M[d,j,i].items():buf.extend((dst[k,v],n,(c*s)%p))
            raw=buf.tobytes()
            rank=int(subprocess.check_output([exe],input=raw));total+=rank
            blocks.append([d,list(key),len(src),len(dst),rank,sha256(raw).hexdigest()])
        sums.append(total)
    assert sums==[3840,14002] and H[2]*256-sum(sums)==78
    return dict(prime=p,graph=T,query_sha256=query_hash,hilbert=H,clifford_square_remainder=0,
                ranks=sums,blocks=blocks,reduced_h2_upper=78)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path);args=ap.parse_args()
    hilbert_check()
    premise=sha256(PREMISE.read_bytes()).hexdigest()
    assert premise=='69f3ac79dca79dd8392cabb2ba61dfad0a92f50fc8b40c61167efb22c3564899'
    with tempfile.TemporaryDirectory() as td:
        base=Path(td); source=base/'rank.c';exe=base/'rank';source.write_text(C_RANK)
        flags=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))
        subprocess.run(['cc','-O3',str(source),*flags,'-o',str(exe)],check=True)
        data=dict(premise_sha256=premise,weyl_hilbert_check=True,
                  checks=[run(p,exe) for p in (32003,65521)])
    msg=json.dumps(data,indent=2)+'\n'
    if args.output:args.output.write_text(msg)
    else:print(msg,end='')
