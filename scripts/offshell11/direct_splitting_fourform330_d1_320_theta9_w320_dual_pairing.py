#!/usr/bin/env python3
"""Invariant nondegenerate bilinear pairing on the physical W320 target."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST=BASE/'theta9_w320_physical_highest.json'
OUT=BASE/'theta9_w320_dual_pairing.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest=json.loads(HIGHEST.read_text())
    if not highest['passed']:raise AssertionError('physical highest')
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    eta=np.diag([1,-1]+[1]*9)
    dual_gamma=[c@x@(-c) for x in gamma]
    B=np.kron(eta,-c)
    if np.count_nonzero(B@B+np.eye(352)):
        raise AssertionError('bilinear degeneracy')
    P=np.zeros((352,352),dtype=complex)
    for a in range(11):
        for b in range(11):
            P[a*32:(a+1)*32,b*32:(b+1)*32]=(
                (11*np.eye(32) if a==b else 0)-eta[b,b]*dual_gamma[a]@dual_gamma[b])
    if np.count_nonzero(P@P-11*P):
        raise AssertionError('projector polynomial')
    if np.count_nonzero(P.T@B-B@P):
        raise AssertionError('projector not B-self-adjoint')
    if np.trace(P)!=11*320:
        raise AssertionError('projector rank')
    lie_checks={}
    for i,j in itertools.combinations(range(9),2):
        S=h[i]@h[j]/2
        V=np.zeros((11,11),dtype=complex)
        V[2+i,2+j]=1;V[2+j,2+i]=-1
        J=np.kron(V,np.eye(32))+np.kron(np.eye(11),-S.T)
        residual=int(np.count_nonzero(J.T@B+B@J))
        lie_checks[f'{i},{j}']=residual
    if any(lie_checks.values()):
        raise AssertionError('bilinear Lie invariance')
    mutant=B.copy();mutant[0,0]+=1
    S=h[0]@h[1]/2
    V=np.zeros((11,11),dtype=complex);V[2,3]=1;V[3,2]=-1
    J=np.kron(V,np.eye(32))+np.kron(np.eye(11),-S.T)
    mutation=int(np.count_nonzero(J.T@mutant+mutant@J))
    if not mutation:raise AssertionError('bilinear mutation inactive')
    blocks={}
    for label,item in highest['blocks'].items():
        rows=[]
        for index in item['selected_independent_seed_indices']:
            w=np.zeros(352,dtype=complex)
            for a,alpha,re,im in item['projected_basis_sparse'][index]:
                w[a*32+alpha]=complex(re,im)
            row=w@B
            if np.any(row@P-11*row):
                raise AssertionError('highest covector outside W320')
            rows.append([[i,int(round(z.real)),int(round(z.imag))]
                         for i,z in enumerate(row) if z])
        if len(rows)!=(4 if label=='16' else 2):
            raise AssertionError('highest covector count')
        blocks[label]={'covector_rows':rows,'nonzero_counts':[len(x) for x in rows]}
    report={'schema':'direct-splitting-fourform330-theta9-w320-dual-pairing-v1',
            'passed':True,'bilinear':'B_W=diag(1,-1,1^9) tensor (-C)',
            'B_squared_minus_identity':True,'P_squared_11P':True,
            'P_B_self_adjoint':True,'P_rank':320,
            'cartesian_lie_generators_checked':len(lie_checks),
            'cartesian_lie_nonzero_residuals':sum(lie_checks.values()),
            'single_entry_mutation_residuals':mutation,
            'highest_covectors':blocks,
            'bindings':{str(HIGHEST.relative_to(ROOT)):sha(HIGHEST)},
            'boundary':'Exact invariant nondegenerate W320 bilinear and highest covectors. Theta-nine exterior highest pairing and 372-row completeness remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'W320_rank':320,'Lie_checks':len(lie_checks),'mutation':mutation}))


if __name__=='__main__':main()
