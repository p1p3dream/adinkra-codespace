#!/usr/bin/env python3
"""Independent exact unsym YXKpsi witness and modular-rank replay."""

import hashlib
import itertools
import json
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

from p04_aux330_composition_screen import gamma_data,SOURCE
import p04_aux_mixed_y_gauge_gate as gate

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
SOLUTION=BASE/'solution_receipt.json'
TARGET=BASE/'y_gauge_receipt.json'
RANK=BASE/'y_gauge_rank.json'
OUT=BASE/'y_gauge_independent_audit.json'
ETA=(-1,)+(1,)*10

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def dense(permutation):
    out=np.zeros((32,32),dtype=np.int64)
    for j,(i,z) in enumerate(permutation):out[i,j]=z
    return out

gperm,cperm=gamma_data()
G=tuple(dense(x) for x in gperm)
C=dense(cperm)
I=np.eye(32,dtype=np.int64)

@lru_cache(None)
def word(axes):
    out=I
    for a in axes:out=out@G[a]
    return out

def antisym_b(axes,eps):
    if len(set(axes))<len(axes):return np.zeros(32,dtype=np.int64)
    sign=-1 if sum(axes[i]>axes[j] for i in range(len(axes)) for j in range(i+1,len(axes)))%2 else 1
    return sign*(C@word(tuple(sorted(axes))))[:,eps]

def hook_x(k,i,J,eps):
    v=0;d=11
    out=np.zeros(32,dtype=np.int64)
    if i==v:out+=k*(d-k+1)*ETA[v]*antisym_b(J,eps)
    for r,j in enumerate(J):
        rest=J[:r]+J[r+1:]
        if j==v:out+=(d-k+1)*(-1)**r*ETA[v]*antisym_b((i,)+rest,eps)
        if i==j:out-=(k+1)*(-1)**r*ETA[i]*antisym_b((v,)+rest,eps)
    return out

def h1_x(i,j,eps):
    out=np.zeros(32,dtype=np.int64)
    if i==0:out+=11*ETA[0]*antisym_b((j,),eps)
    if j==0:out+=11*ETA[0]*antisym_b((i,),eps)
    if i==j:out-=2*ETA[i]*antisym_b((0,),eps)
    return out

def y_entry(name,index,order,alpha,u,s):
    if name.startswith('form'):
        factors={'A':word(index),'p':G[0],'u':G[u]}
        metric=ETA[u]
        for a in index:metric*=ETA[a]
        orders=(index,)
    elif name=='hook1':
        a,b=index;metric=ETA[u]*ETA[a]*ETA[b]
        orders=((a,b),(b,a)) if a!=b else ((a,b),)
    else:
        i,J=index;factors={'A':word(J),'i':G[i],'p':G[0],'u':G[u]}
        metric=ETA[u]*ETA[i]
        for a in J:metric*=ETA[a]
        orders=((i,J),)
    total=0
    for orientation in orders:
        if name=='hook1':
            a,b=orientation;factors={'a':G[a],'b':G[b],'p':G[0],'u':G[u]}
        action=I
        for item in order:action=action@factors[item]
        total+=metric*int(action[s,alpha])
    return total

def manual_cell(alpha,beta,eps,u,s,coefficients):
    total=0;by_irrep={}
    for name,matrix in coefficients.items():
        old=total
        if name.startswith('form'):
            r=int(name[-1]);indices=itertools.combinations(range(11),r)
            orderlist=list(itertools.permutations('Apu'))
        elif name=='hook1':
            indices=itertools.combinations_with_replacement(range(11),2)
            orderlist=list(itertools.permutations('abpu'))
        else:
            k=int(name[-1]);indices=((i,J) for i in range(11) for J in itertools.combinations(range(11),k))
            orderlist=[('A','p','i','u'),('A','p','u','i'),('i','p','u','A'),('p','A','u','i')]
        for index in indices:
            if name.startswith('form'):
                if 0 in index:
                    pos=index.index(0);other=index[:pos]+index[pos+1:]
                    x0=ETA[0]*(-1 if pos%2 else 1)*int(antisym_b(other,eps)[beta])
                    x1=0
                else:
                    x0=0;x1=int(antisym_b((0,)+index,eps)[beta])
                xvalues=(x0,x1)
            elif name=='hook1':xvalues=(int(h1_x(*index,eps)[beta]),)
            else:
                i,J=index;xvalues=(int(hook_x(int(name[-1]),i,J,eps)[beta]),)
            for kind,x in enumerate(xvalues):
                if not x:continue
                for q,order in enumerate(orderlist):
                    c=coefficients[name][kind][q]
                    if c:total+=c*x*y_entry(name,index,order,alpha,u,s)
        by_irrep[name]=total-old
    return total,by_irrep

def insert(v,basis,p):
    row=[x%p for x in v]
    for pivot,old in sorted(basis.items()):
        z=row[pivot]
        if z:row=[(x-z*y)%p for x,y in zip(row,old)]
    pivot=next((i for i,z in enumerate(row) if z),None)
    if pivot is None:return False
    inv=pow(row[pivot],-1,p)
    basis[pivot]=[(x*inv)%p for x in row]
    return True

def main():
    solution=json.loads(SOLUTION.read_text());target=json.loads(TARGET.read_text());rank_receipt=json.loads(RANK.read_text())
    assert solution['passed'] and target['passed'] and rank_receipt['passed']
    den=solution['common_denominator'];assert den==38720
    coeff={x['irrep']:[[int(Fraction(v)*den) for v in row] for row in x['coefficient_matrix']]
           for x in solution['per_irrep']}
    a,by_a=manual_cell(0,2,17,1,19,coeff)
    b,by_b=manual_cell(2,0,17,1,19,coeff)
    assert (a,b)==(392040,-392040)
    assert tuple(target['first_nonzero_transverse_witness'])==(0,2,17,1,19,a)
    triples=rank_receipt['independent_input_triples']
    assert len(triples)==320
    basis1={};basis2={};digest=hashlib.sha256();symmetric=0
    for alpha,beta,eps in triples:
        v=gate.vector(alpha,beta,eps)[32:]
        w=gate.vector(beta,alpha,eps)[32:]
        assert all(x+y==0 for x,y in zip(v,w))
        symmetric+=len(v)
        assert insert(v,basis1,65521) and insert(v,basis2,65519)
        for x in v:digest.update(struct.pack('<q',x))
    assert len(basis1)==len(basis2)==320
    assert symmetric==rank_receipt['symmetric_transverse_zero_checks']==102400
    assert digest.hexdigest()==rank_receipt['selected_output_sha256']
    result={'schema':'p04-aux-mixed-y-gauge-independent-audit-v1','passed':True,
            'manual_witness':[0,2,17,1,19,a],
            'manual_witness_by_irrep':by_a,
            'manual_symmetric_partner_by_irrep':by_b,
            'manual_symmetric_sum':a+b,
            'rank_mod_65521':320,'rank_mod_65519':320,
            'rational_rank_by_ambient_upper_bound':320,
            'symmetric_zero_checks_on_rank_basis':symmetric,
            'selected_output_sha256':digest.hexdigest(),
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,SOLUTION,TARGET,RANK)},
            'scope':'Independent one-cell direct dense-gamma X/Y reconstruction plus exact selected-column modular rank replay. The displayed minimal K_A=im X Kpsi does not descend through the fixed old fermion gauge. Larger auxiliary gauge graphs, changed quotients or dynamics remain open.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT),a,b)

if __name__=='__main__':main()
