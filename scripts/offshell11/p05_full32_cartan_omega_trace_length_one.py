#!/usr/bin/env python3
"""Bind the exact length-one statement to the literal trace charge on the pinned trait."""
import json
import shutil
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import p05_full32_cartan_omega_traceless_full_trait as T

L,N,B,S,PT = T.L,T.N,T.B,T.S,T.PT
TRACE_SHA='f6c5110034362ba9bd5c00d719630eb1401e327254be5311c52b69fbdffdc86f'
WHOLE_SHA='8f59b002e2c73363060417aa1c5261c1f86a0b3cc3783231ff2df858eb3d7bd7'
CHANGED_SHA='35024ddbb971b4a953bb56a0772e3035d89e7a91a73c31f4a0b9a1bf6c95b473'


def trace(v):
    out=defaultdict(F)
    for (r,u,m,e),c in v.items():
        for j,s in T.bylabel[T.labs[e]].items():
            if j<16:
                out[r,u,m,j]+=c*s
    return B.clean(out)


def solve(exe):
    second=T.A.read('rotation_gauge_second_order',T.A.SECOND)
    changed=T.A.read('changed_vector_complex',CHANGED_SHA)
    trace_receipt=T.A.read('omega_radical_trace',TRACE_SHA)
    full=T.A.read('omega_traceless_full_trait',WHOLE_SHA)
    assert full['complete_regular_trait_class_zero']
    U=[v for r,q in enumerate((20,25,8)) for v in N.panel(
        2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
    z=S.Z
    u=L.lin(map(F,second['first_order']['particular_coefficients']),U)
    assert T.A.digest(u)==changed['evaluation_sha256']['u']
    omega=T.D(u)
    assert T.A.digest(omega)==changed['evaluation_sha256']['omega']
    rz=trace(T.both(z,False))
    ru_mz=trace(L.lin([1,1],[T.both(u,False),T.both(z,True)]))
    mu=trace(T.both(u,True))
    ro=trace(T.both(omega,False))
    mo=trace(T.both(omega,True))
    assert T.A.digest(ro)==trace_receipt['projection_eval_sha256']
    assert trace_receipt['literal_projected_class_is_nonboundary']
    C=[v for r in range(2) for v in T.basis(1,r,exe)]
    coeffs,freedom,rank=T.ensure(T.raw(rz),[T.d(v) for v in C])
    assert rank==12 and len(freedom)==3
    a0=trace(L.lin(coeffs,C))
    assert T.d(a0)==rz
    p0=L.lin([1,-1],[T.D(a0),ru_mz])
    p1=L.lin([-1],[mu])
    assert not T.d(p0)
    assert L.lin([1,1],[T.D(p0),T.d(p1)])==ro
    assert T.D(p1)==mo
    return {
        'schema':'p05-full32-cartan-omega-trace-length-one-v1',
        'central_trace_receipt_sha256':TRACE_SHA,
        'selected_changed_vector_sha256':CHANGED_SHA,
        'traceless_full_trait_sha256':WHOLE_SHA,
        'bound_literal_trace_evaluation_sha256':T.A.digest(ro),
        'first_cleanup_input_dimensions':[12,3],
        'first_cleanup_input_rank':rank,
        'first_cleanup_coefficients_before_trace_projection':list(map(str,coeffs)),
        'primitive_evaluation_sha256':[T.A.digest(p0),T.A.digest(p1)],
        'primitive_support':[len(p0),len(p1)],
        'exact_trait_equation':'d(delta)(p0+delta*p1)=delta*P16*R(delta)*omega',
        'verified_polynomial_coefficients':[0,1,2],
        'trace_class_annihilator':'(delta)',
        'scope':'Selected charge image on the pinned momentum trait. No cochain completion.'
    }


def main():
    with TemporaryDirectory(prefix='p05-cartan-trace-length-') as tmp:
        source=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
        exe=str(Path(tmp)/'kernel')
        cc=shutil.which('c++') or shutil.which('clang++')
        assert cc
        subprocess.run([cc,'-O3','-std=c++17',str(source),'-o',exe],check=True)
        print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':
    main()
