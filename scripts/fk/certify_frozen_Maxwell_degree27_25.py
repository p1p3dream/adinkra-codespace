#!/usr/bin/env python3
"""Exact degree-27 witness and degree-25 normalization obstruction in 71 inputs."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import Z,evaluate,gaussian_solve,independent,modvec,numbers
from reconstruct_frozen_Maxwell_weighted import certify_span,combine,trim
from solve_frozen_Maxwell_global_metric_bands import gmul
from transport_frozen_Maxwell_receivers import digest


def pair(rows):
    return [tuple(int(v) for v in z) for z in rows]


def run(root,stage,weights,capacity,export,prev,out):
    b=json.loads(prev.read_text())
    H=[pair(q) for q in b['basis']]
    norm=pair(b['top_normalization'])
    rhs=tuple(map(int,b['right_hand_side']))
    assert len(H)==34 and len(norm)==71
    assert all(len(x)==71 for x in H)
    C=json.loads(capacity.read_text())
    assert C['input_sha256']==dict(packet=digest(stage),weights=digest(weights))
    M,hashes=combine(root,C,stage,weights)
    e=json.loads(export.read_text())
    assert e['D27'] is None and e['E27'] is None
    assert len(M['D25'][0])==len(e['D25'])==6 and len(M['E25'][0])==0
    G=np.array(H,dtype=object)
    D=[(G[...,0],G[...,1])]
    index={k:int(len(G)) for k in ('D27','E27')}
    nonzero={}
    labels=[['upper',j] for j in range(len(H))]
    for k in ('D27','E27'):
        a,b,it=trim(*M[k])
        D.append((a,b))
        nonzero[k]=int(len(it))
        labels.extend([k,int(q)] for q in it)
    u,v=(np.concatenate([r[k] for r in D]).astype(object,copy=False) for k in range(2))
    print('complete exact degree-27 rows',len(u),flush=True)
    rows,cols,rel=certify_span(u,v)
    assert len(rows)==48
    lower=[list(zip(u[j],v[j],strict=True)) for j in rows]
    _,co=independent(map(modvec,lower+[norm]))
    assert len(co)==49
    L=lower+[norm]
    y=gaussian_solve([[r[j] for j in co] for r in L],[Z]*48+[rhs])
    trial=dict(zip(co,y,strict=True))
    assert all(evaluate(r,trial)==Z for r in lower)
    assert evaluate(norm,trial)==rhs
    print('degree 27 exact witness, rank',len(rows),flush=True)
    last=[list(zip(q,w,strict=True)) for q,w in zip(*M['D25'],strict=True)]
    aug=lower+last
    _,I=independent(map(modvec,aug))
    assert len(I)==len(aug)==54
    coeff=gaussian_solve([[r[k] for r in aug] for k in I],[norm[k] for k in I])
    left=dict(enumerate(coeff))
    for j in range(71):
        assert evaluate([r[j] for r in aug],left)==norm[j],j
    assert any(any(z) for z in coeff[-len(last):])
    Q=list(zip(M['D25'][0],M['D25'][1],strict=True))
    fail=sum(evaluate(list(zip(a,b)),trial)!=Z for a,b in Q)
    assert fail
    result=dict(schema='11d-frozen-Maxwell-degree27-pass-degree25-exact-stop-v1',
        input_sha256=dict(stage=digest(stage),weights=digest(weights),capacity=digest(capacity),
                           selected_field_rows=digest(export),previous_exact_basis=digest(prev)),
        field_residue_files=hashes,degree27_nonzero_rows=nonzero,degree27_exact_joint_rank=48,
        degree27_exact_rank_with_Maxwell_normalization=49,degree27_normalized_affine_dimension=22,
        degree27_complete_row_span_cells=int(u.size),
        degree27_selected_basis_rows=[labels[j] for j in rows],
        degree27_span_pivot_columns=cols,degree27_exact_normalized_witness=numbers(trial),
        exact_selected_D25_row_numbers=e['D25'],
        exact_degree25_normalization_row_combination=numbers(left),
        verified_exact_degree25_linear_obstruction_columns=71,
        selected_D25_rows_nonzero_on_this_degree27_witness=fail,
        no_degree25_normalized_witness_in_the_71_input_subspace=True,
        scope=('A full degree-27 witness and a degree-25 failure in the 71-input source; '
               'the degree-25 proof uses exact linear dependence of the normalization row '
               'on imposed constraints and does not presume characteristic-zero rank of the entire tail.'))
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('degree 27 rank 48 / 49, exact 71-input degree-25 normalization obstruction',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','stage','weights','capacity','export','prev','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.root,a.stage,a.weights,a.capacity,a.export,a.prev,a.out)
