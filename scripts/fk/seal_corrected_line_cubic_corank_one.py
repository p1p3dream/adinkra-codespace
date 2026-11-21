#!/usr/bin/env python3
"""Literal control for the corank-one null-Hessian survivor exclusion."""

import argparse
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import CUBIC, N, P, SIG, coo, cols, metric, sha
from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford


def read(f):
    return json.loads(f.read_bytes())


def write(f,x):
    f.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')


def fixture_cubic():
    C=np.zeros((11,11,11),dtype=np.int64)
    C[0,0,0]=1
    for j in range(1,11):
        for a,b,c in set(permutations((0,j,j))):C[a,b,c]=1
    return C


def euler(g,u):
    t=clifford(g,u,False)
    e=clifford(g,clifford(g,t,False),True)
    axpy(e,t,-2)
    return e


def check_insertion(g):
    W=lambda a:clifford(g,a,True)
    T=lambda a:clifford(g,a,False)
    for a in range(11):
        for s in range(32):
            X={(1<<a,s):1}
            V=W(T(X))
            axpy(V,X,-1)
            assert euler(g,W(X))=={k:18*c for k,c in V.items()}
            assert T(W(T(X)))=={k:11*c for k,c in T(X).items()}
    return 352


def augment(C,g,A):
    N0=11*66*32
    n=11*11*32
    B=[dict(x) for x in A]
    pack=lambda k,b,s:32*(11*k+b)+s
    for k in range(11):
        for b in range(11):
            if k==b:continue
            for s in range(32):
                E=euler(g,{((1<<k)|(1<<b),s):1 if k<b else -1})
                for (m,j),v in E.items():
                    assert m.bit_count()==1
                    B[pack(k,b,s)][N0+32*(m.bit_length()-1)+j]=v
    # Replay the 32 new literal pairs Y=diag(1,-1,...) x epsilon,
    # psi=-e_0 Gamma(x) epsilon. They are not inherited vector gauges.
    seen=set()
    for s in range(32):
        ids={}
        for b in range(11):
            ids[n+pack(b,b,s)]=1 if b==0 else -1
            j,z=g[b][s]
            ids[pack(0,b,j)]=-int(SIG[b])*z
        acc={}
        for k,z in ids.items():axpy(acc,B[k],z)
        assert all(k>=N0 for k in acc)
        r=[k for k,v in acc.items() if k//32==N0//32+1 and v]
        assert len(r)==1 and r[0] not in seen
        seen.add(r[0])
    assert len(seen)==32
    # The 352 literal gradients remain in the augmented kernel. Their
    # extra Euler rows cancel by ordinary exterior exactness.
    for k in range(11):
        for s in range(32):
            v={}
            for a in range(11):
                for j in range(11):
                    if C[j,a,k]:axpy(v,B[pack(j,a,s)],int(C[j,a,k]))
                t,c=g[a][s]
                axpy(v,B[n+pack(k,a,t)],int(SIG[a])*c)
            assert not v
    return B


def stage(fixture,out):
    out.mkdir(parents=True,exist_ok=True)
    C=fixture_cubic()
    g=read(fixture)['gamma_columns']
    J=np.einsum('kii,i->k',C,SIG)
    assert J.tolist()==[9]+[0]*10
    # Check the polynomial identity H(x) diag(1,-1,...) x = -q e0.
    D=(C*np.asarray([1]+[-1]*10)[None,None,:])
    D=D+D.transpose(0,2,1)
    expect=np.zeros_like(D)
    expect[0]=-2*np.diag(SIG)
    assert np.array_equal(D,expect)
    # The lower-right ten-by-ten block of H is x0 I.
    assert np.array_equal(C[1:,1:,0],np.eye(10,dtype=np.int64))
    assert not C[1:,1:,1:].any()
    n=check_insertion(g)
    A=metric(C,g)
    B=augment(C,g,A)
    cases={'catalecticant':coo(out/'catalecticant.coo',cols(C.reshape(N,-1)),11),
           'uncurled_metric':coo(out/'uncurled_metric.coo',A,11*66*32),
           'plus_Rarita_Euler':coo(out/'plus_Rarita_Euler.coo',B,11*66*32+352)}
    write(out/'manifest.json',dict(schema='11d-cubic-corank-one-rarita-control-stage-v1',
                prime=P,gamma_fixture_sha256=sha(fixture),trace=J.tolist(),
                cubic=[int(C[q]) for q in CUBIC],constant_Euler_insertion_columns=n,
                proved_generic_corank_on_null=1,analytic_independent_metric_kernel=384,
                analytic_independent_augmented_kernel=352,shapes=cases))
    print(cases,flush=True)


def seal(fixture,manifest,gpu,out):
    x,y=map(read,(manifest,gpu))
    assert x['gamma_fixture_sha256']==sha(fixture) and y['manifest_sha256']==sha(manifest)
    C=fixture_cubic()
    assert x['cubic']==[int(C[q]) for q in CUBIC]
    for k,want in {'catalecticant':11,'uncurled_metric':7360,'plus_Rarita_Euler':7392}.items():
        a,b=x['shapes'][k],y['results'][k]
        assert [b['rows'],b['columns'],b['input_sha256']]==[a['rows'],a['columns'],a['sha256']]
        assert b['rank']==want and b['prime']==P
    assert x['shapes']['uncurled_metric']['columns']-x['analytic_independent_metric_kernel']==7360
    assert x['shapes']['plus_Rarita_Euler']['columns']-x['analytic_independent_augmented_kernel']==7392
    write(out,dict(schema='11d-cubic-corank-one-rarita-control-seal-v1',
                   scope='Literal ordinary target control. The extra metric-only fields are not claimed to lift to the corrected 77-column source.',
                   input_sha256={k:sha(v) for k,v in dict(fixture=fixture,stage=manifest,gpu=gpu).items()},
                   metric_kernel_mod_actual_gradient=32,coupled_metric_Euler_kernel_mod_actual_gradient=0,
                   verified_column_identity_for_Euler_on_Clifford_insertion=352))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('stage')
    for k in ('fixture','out'):a.add_argument(k,type=Path)
    b=sub.add_parser('seal')
    for k in ('fixture','manifest','gpu','out'):b.add_argument(k,type=Path)
    x=vars(p.parse_args())
    (stage if x.pop('mode')=='stage' else seal)(**x)
