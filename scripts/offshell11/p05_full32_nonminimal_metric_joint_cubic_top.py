#!/usr/bin/env python3
"""Exact polarized metric gauge identity and closure witness for the top extension."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def push(N, form):
    z=defaultdict(int)
    for (i,j,m),c in form.items():
        for t,n,w in N[i]:
            z[t,j,tuple(sorted(m+n))]+=c*w
        for t,n,w in N[j]:
            z[i,t,tuple(sorted(m+n))]+=c*w
    return {k:v for k,v in z.items() if v}


def main():
    root=Path(__file__).resolve().parents[2]
    src=(root/'docs/11d-offshell-work/P05/'
         'p05_full32_nonminimal_metric_five_radical_euler-20261203.json')
    rec=json.loads(src.read_text())
    dg=sha256(src.read_bytes()).hexdigest()
    assert dg=='159157d121885f6838ae1d9b97269303da76b8bd76337f44e2c1457461333316'
    word=tuple(rec['theta_six_word'])
    coef=rec['coefficient_gaussian_integer_before_common_nonzero_normalizations']
    assert coef==[-5057100722995200,0]
    # Formal transverse coefficients z_j, no specialization in the cubic.
    k,ell=9,10
    N={k:[],ell:[(i,(i,),1) for i in range(9)]}
    N.update({i:[(k,(i,),-1)] for i in range(9)})
    z={(ell,ell,()):1}
    for _ in range(3):
        z=push(N,z)
    expect={}
    for i in range(9):
        for j in range(9):
            m=tuple(sorted((i,i,j)))
            expect[k,j,m]=-3
            expect[j,k,m]=-3
    assert z==expect
    # Closure test uses the saved coefficient, not a rerun of that evaluator.
    basis=(root/'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin')
    assert sha256(basis.read_bytes()).hexdigest()==rec['bound_archives_sha256'][
        'h_spinor_1760_physical_join_v1/device_report.json.basis.bin']
    G=np.memmap(basis,dtype='i1',mode='r',offset=16392,shape=(11,32,32)).astype(np.int64)
    C=np.memmap(basis,dtype='i1',mode='r',offset=16392+11264,shape=(32,32)).astype(np.int64)
    MK=C@(G[0]-G[1])
    terms={j:(int(MK[16,j]),int(MK[18,j])) for j in range(32)
           if MK[16,j] or MK[18,j]}
    assert terms=={16:(2,0),18:(0,2)} and not set(word)&set(terms)
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-joint-cubic-top-v1',
        'bound_literal_y6_receipt_sha256':dg,
        'formal_transverse_cubic_tensor_terms':len(z),
        'cubic_metric_gauge_parameter':'-3 (sum z_i^2) (sum z_i e_i)',
        'enlarged_spin_invariant_joint_cubic_extension':'Y7=-Theta (d_k x)_{theta6}',
        'pinned_top_satisfied':True,
        'closure_witness_spectator_dual_to':16,
        'closure_witness_theta_word':word,
        'momentum_wedge_nonzero_theta_labels_at_active_point':list(terms),
        'M_k_Y5_vanishes_in_witness_coordinate_for_every_Y5':True,
        'specific_extension_closed':False,
        'scope':'All-direction pass for the enlarged pinned-top cubic test only; exact closure failure of this explicit extension, not of arbitrary nuisance-slot modifications.',
    },indent=2))


if __name__=='__main__':
    main()
