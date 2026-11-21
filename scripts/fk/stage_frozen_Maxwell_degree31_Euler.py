#!/usr/bin/env python3
"""Literal ordinary Maxwell and Rarita Euler coefficient banks at the open pair."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford,wedge


def run(fixture,out):
    c=json.loads(fixture.read_text())
    assert sha256(fixture.read_bytes()).hexdigest()=='869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'
    p=tuple(1 if k==7 else 1j if k==8 else 0 for k in range(11))
    G=c['gamma_columns']
    F3=[sum(1<<i for i in f) for f in combinations(range(11),3)]
    ix={z:k for k,z in enumerate(F3)}
    T=lambda x:clifford(G,x,False)
    W=lambda x:clifford(G,x,True)
    m=np.zeros((165,165,2),dtype=np.int16)
    n=np.zeros((352,5280,2),dtype=np.int16)
    for j,f in enumerate(F3):
        A={(f,0):1}
        Euler=wedge(p,wedge(p,A),contract=True)
        control=dict(Euler)
        axpy(control,wedge(p,wedge(p,A,contract=True)),1)
        assert not control
        for (z,_),a in Euler.items():
            m[ix[z],j]=[int(complex(a).real),int(complex(a).imag)]
        for d,(s,z) in enumerate(c['C_inverse_columns']):
            t=T(T({(f,s):z}))
            psi=W(T(t))
            axpy(psi,t,-15)
            curl=wedge(p,psi)
            E=T(curl)
            for (f1,k),a in E.items():
                n[(f1.bit_length()-1)*32+k,j*32+d]=[int(complex(a).real),int(complex(a).imag)]
    out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/'Euler-banks.npz',Maxwell=m,Rarita=n)
    result=dict(schema='11d-frozen-Maxwell-degree31-Euler-banks-v1',
        bank_sha256=sha256((out/'Euler-banks.npz').read_bytes()).hexdigest(),
        Maxwell_Euler_full_shape=list(m.shape),Rarita_Euler_full_shape=list(n.shape),
        Maxwell_Euler_maximum_gaussian_l1_row_sum=int(np.abs(m).sum(axis=(1,2)).max()),
        Rarita_Euler_maximum_gaussian_l1_row_sum=int(np.abs(n).sum(axis=(1,2)).max()),
        Maxwell_Euler_null_anticommutator_controls=165,Rarita_common_scale=540)
    (out/'Euler-banks.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.fixture,a.out)
