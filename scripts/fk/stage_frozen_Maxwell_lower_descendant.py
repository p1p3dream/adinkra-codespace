#!/usr/bin/env python3
"""Literal E(p) times primitive(D A3) bank for the next Maxwell band."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford, wedge


def sha(f):
    return sha256(f.read_bytes()).hexdigest()


def validate(fixture,artifact):
    assert sha(fixture)=='869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'
    cl=json.loads(fixture.read_text())
    G=cl['gamma_columns']
    c=cl['C_inverse_columns']
    forms=lambda r:tuple(sum(1<<j for j in f) for f in combinations(range(11),r))
    form3,form4=forms(3),forms(4)
    fi={f:i for i,f in enumerate(form4)}
    T=lambda x:clifford(G,x,False)
    W=lambda x:clifford(G,x,True)
    TT=lambda x:T(T(x))
    WW=lambda x:W(W(x))
    p=tuple(1 if a==7 else 1j if a==8 else 0 for a in range(11))

    def primitive_2160(x):
        t=TT(x)
        r={k:2160*v for k,v in x.items()}
        y=W(T(t))
        axpy(y,t,-15)
        axpy(r,WW(y),1)
        return r

    for a in range(11):
        for j in range(32):
            y=WW({(1<<a,j):1})
            assert not primitive_2160(y)

    offsets=[0]
    rows=[]; re=[]; im=[]
    hist={}
    largest=0
    for f in form3:
        for j,(l,z) in enumerate(c):
            X={(f,l):z}
            Y=primitive_2160(X)
            assert not TT(Y)
            Z=wedge(p,Y)
            # Independent placement of the momentum curl on both terms:
            # E nabla A + W^2 E psi/4, scaled by the same exact factor.
            u=TT(X)
            psi=W(T(u))
            axpy(psi,u,-15)
            check={k:2160*v for k,v in wedge(p,X).items()}
            axpy(check,WW(wedge(p,psi)),1)
            assert Z==check
            for (g,t),v in sorted(Z.items()):
                assert complex(v).real==int(complex(v).real) and complex(v).imag==int(complex(v).imag)
                rows.append(32*fi[g]+t)
                re.append(int(complex(v).real)); im.append(int(complex(v).imag))
                largest=max(largest,abs(re[-1]),abs(im[-1]))
            offsets.append(len(rows))
            hist[len(Z)]=hist.get(len(Z),0)+1
    assert len(offsets)==5281 and largest<2**31
    artifact.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(artifact/'raw-DA3-primitive-curl.npz',
        offsets=np.asarray(offsets,dtype=np.uint32),rows=np.asarray(rows,dtype=np.uint32),
        real=np.asarray(re,dtype=np.int32),imag=np.asarray(im,dtype=np.int32),
        form3=np.asarray(form3,dtype=np.uint16),form4=np.asarray(form4,dtype=np.uint16))
    meta=dict(schema='11d-frozen-Maxwell-next-band-literal-descendant-bank-v1',
        fixture_sha256=sha(fixture),operator_sha256=sha(artifact/'raw-DA3-primitive-curl.npz'),
        literal_inputs=5280,literal_outputs=10560,nonzero_coefficients=len(rows),
        common_output_divisor=2160,largest_gaussian_component=largest,column_sparsities=hist,
        reconstructed_E_nabla_A_plus_W2_E_psi_over_four=5280,
        reduced_primitive_inputs_with_zero_double_trace=5280,
        trace_band_kill_controls=352,
        complex_null_covector={'7':['1','0'],'8':['0','1']},
        scope=('For each PBW output word apply this bank to the raw Cartesian D A3 '
               'coefficients. At degree 31 those are wedge on A3 degree 30 and '
               'Clifford contraction on A3 degree 32. Source coefficients have '
               'not yet been contracted with this bank.'))
    (artifact/'descendant-bank.json').write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')
    print(meta['literal_inputs'],meta['literal_outputs'],len(rows),largest,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    validate(a.fixture,a.output)
