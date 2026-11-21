#!/usr/bin/env python3
"""Independent polynomial and null-fiber replay of the STF54 parameter module."""
from __future__ import annotations

import hashlib
import itertools
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
GLOBAL = BASE / "hook_stf54_global_syz.json"
LOCAL = BASE / "hook_stf54_275_dvr_rank.json"
OUT = BASE / "hook_stf54_syzygy_independent_audit.json"
ETA = (-1,) + (1,)*10


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def basis():
    """Separate offdiagonal-first basis of symmetric tracefree covariant forms."""
    out = []
    for i,j in itertools.combinations(range(11), 2):
        h = {(i,j):1, (j,i):1}
        out.append(h)
    for i in range(1,11):
        out.append({(0,0):1,(i,i):1})
    assert len(out)==65
    assert all(sum(ETA[i]*h.get((i,i),0) for i in range(11))==0 for h in out)
    return out


def modular_rank(matrix: list[list[int]], prime: int) -> int:
    a = [[z%prime for z in row] for row in matrix]
    rows, cols = len(a),len(a[0])
    rank=0
    for col in range(cols):
        pivot=next((i for i in range(rank,rows) if a[i][col]),None)
        if pivot is None:continue
        a[rank],a[pivot]=a[pivot],a[rank]
        inv=pow(a[rank][col],-1,prime)
        a[rank][col:]=[(z*inv)%prime for z in a[rank][col:]]
        for i in range(rank+1,rows):
            factor=a[i][col]
            if factor:a[i][col:]=[(x-factor*y)%prime for x,y in zip(a[i][col:],a[rank][col:])]
        rank+=1
        if rank==rows:break
    return rank


def bareiss(matrix: list[list[int]]) -> int:
    a=[row[:] for row in matrix]
    n=len(a)
    sign=1;previous=1
    for k in range(n-1):
        if not a[k][k]:
            j=next(j for j in range(k+1,n) if a[j][k])
            a[k],a[j]=a[j],a[k]
            sign=-sign
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator=a[i][j]*pivot-a[i][k]*a[k][j]
                assert numerator%previous==0
                a[i][j]=numerator//previous
        for i in range(k+1,n):a[i][k]=0
        previous=pivot
    return sign*a[-1][-1]


def main() -> None:
    global_receipt=json.loads(GLOBAL.read_text())
    local_receipt=json.loads(LOCAL.read_text())
    assert global_receipt['passed'] and local_receipt['passed']
    forms=basis()
    null_p=(1,1)+(0,)*9
    C=[[sum(null_p[a]*h.get((a,b),0) for a in range(11)) for h in forms]
       for b in range(11)]
    assert modular_rank(C,65521)==modular_rank(C,65519)==11
    # This offdiagonal-first minor is a different witness from the producer's.
    pivots=[]
    # Find independent columns with a direct modular incremental rank test.
    for j in range(65):
        trial=pivots+[j]
        if modular_rank([[row[k] for k in trial] for row in C],65521)>len(pivots):
            pivots.append(j)
        if len(pivots)==11:break
    det=bareiss([[row[k] for k in pivots] for row in C])
    assert det and len(pivots)==11
    # Independent Singular presentation with a different basis order and names.
    lines=['ring r=0,(x0,x1,x2,x3,x4,x5,x6,x7,x8,x9,x10),dp;',
           'matrix A[11][65];']
    for j,h in enumerate(forms,1):
        for b in range(11):
            terms=[f'{z}*x{a}' for a in range(11) if (z:=h.get((a,b),0))]
            if terms:lines.append(f'A[{b+1},{j}]='+('+'.join(terms))+';')
    lines += [
        'module S=minbase(syz(A)); module R=minbase(syz(S)); module T=minbase(syz(R));',
        'print("COUNTS"); print(ncols(S)); print(ncols(R)); print(ncols(T));',
        'int q=0; int l=0; int j; for(j=1;j<=ncols(S);j++){if(deg(S[j])==2){q=q+1;}}',
        'for(j=1;j<=ncols(R);j++){if(deg(R[j])==1){l=l+1;}}',
        'print("DEGREES");print(q);print(l);',
        'matrix Z=A*S; int nz=0; int i;',
        'for(i=1;i<=nrows(Z);i++){for(j=1;j<=ncols(Z);j++){if(Z[i,j]!=0){nz=nz+1;}}}',
        'print("COMPOSE");print(nz);',
        'matrix E=S; for(i=1;i<=11;i++){if(i==1 || i==2){E=subst(E,var(i),1);}else{E=subst(E,var(i),0);}}',
        'print("NULLRANK");print(rank(E));quit;',
    ]
    source='\n'.join(lines)+'\n'
    process=subprocess.run(['Singular','-q'],input=source,text=True,capture_output=True,check=True)
    assert not process.stderr and '?' not in process.stdout
    output=process.stdout.strip().splitlines()
    assert output==['COUNTS','1144','5005','11583','DEGREES','1144','5005',
                    'COMPOSE','0','NULLRANK','54'],output
    # The null 275 map is multiplication by the nonzero linear form p_cov.
    # On symmetric tensors over Q this is injective, giving exact rank54.
    assert local_receipt['local_DVR_parameter_basis_rank']==54
    assert all(z==54 for z in local_receipt['new_275_graph_component_mod_s_ranks'].values())
    receipt={
        'schema':'p04-hook-stf54-syzygy-independent-audit-v1',
        'passed':True,
        'primary_global_sha256':sha(GLOBAL),
        'primary_local_sha256':sha(LOCAL),
        'alternative_basis_order':'55 offdiagonal, then 10 tracefree diagonal forms',
        'alternative_null_constraint_rank':11,
        'alternative_constraint_pivots':pivots,
        'alternative_pivot_determinant':det,
        'alternative_Singular_output':output,
        'natural_275_null_rank_reason':'Multiplication by nonzero p_cov is injective in the symmetric polynomial algebra, so the 54-dimensional null kernel maps injectively.',
        'scope':'Independent offdiagonal-first 11x65 presentation, exact null minor and fresh Singular syzygy computation. It confirms 1144 quadratic generators, 5005 linear first relations, 11583 next syzygies and null fiber rank54. It does not establish global Q closure or identify a complete 275 action.',
    }
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det,output)


if __name__=='__main__':main()
