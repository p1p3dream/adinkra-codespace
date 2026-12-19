#!/usr/bin/env python3
"""Verify the corrected-line trace reduction and a diagonal null-trace cubic."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import (
    CUBIC, N, P, SIG, coo, cols, form_maps, metric, sha, tensor,
)
from solve_descendant_prolongations import axpy
from verify_primitive_curvature_local_resolution import clifford

DIAGONAL = (-5, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4)
RANKS = dict(catalecticant=11, form_gauge=495, form_and_q=660,
             flux=120, uncurled_metric=7392)
DENSE_RANKS = {**RANKS, 'form_gauge':594, 'form_and_q':759}


def load(p):
    return json.loads(p.read_text())


def write(p, report):
    p.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')


def stage(fixture, out, dense_null=False):
    out.mkdir(parents=True, exist_ok=True)
    mode='dense_null' if dense_null else 'diagonal'
    C=tensor()[0] if dense_null else np.zeros((N, N, N), dtype=np.int64)
    for j,c in enumerate(DIAGONAL):
        C[j,j,j]=c-int(SIG[j])*sum(int(SIG[i]*C[j,i,i]) for i in range(N) if i!=j)
    t = np.einsum('kii,i->k', C, SIG)
    assert np.all(t) and t @ (SIG*t) == 0
    F, J, G = form_maps(C, t)
    shapes = {}
    for label, matrix in (('catalecticant', C.reshape(N, -1)),
                          ('form_gauge', F), ('form_and_q', J), ('flux', G)):
        shapes[label] = coo(out/(label+'.coo'), cols(matrix), len(matrix))
    A = metric(C, load(fixture)['gamma_columns'])
    shapes['uncurled_metric'] = coo(out/'uncurled_metric.coo', A, N*66*32)
    write(out/'manifest.json', dict(schema='11d-corrected-line-cubic-null-trace-stage-v1',
          prime=P, mode=mode, cubic_tensor_on_sorted_index_triples=[int(C[k]) for k in CUBIC],
          trace_covector=list(map(int, t)),
          trace_covector_square=0, gamma_fixture_sha256=sha(fixture), shapes=shapes))


def w2_on_three_forms(gamma):
    # N=WT on degree three has eigenvalues j(j+6), 0 <= j <= 3.
    # Directly check its annihilating polynomial and T^2 W^2=(N+5)(N+8).
    W = lambda a: clifford(gamma, a, True)
    T = lambda a: clifford(gamma, a, False)
    def shifted(a, shift):
        b = W(T(a))
        axpy(b, a, shift)
        return b
    count = 0
    for axes in combinations(range(11), 3):
        m = sum(1 << i for i in axes)
        for s in range(32):
            x = {(m, s): 1}
            assert T(T(W(W(x)))) == shifted(shifted(x, 5), 8)
            y = x
            for mu in (0, 7, 16, 27):
                y = shifted(y, -mu)
            assert not y
            count += 1
    assert count == 5280
    roots = (0, 7, 16, 27)
    assert not set(roots) & {-5, -8}
    return dict(three_form_columns=count, WT_annihilator_roots=roots,
                nonzero_T2W2_spectral_values=[(a+5)*(a+8) for a in roots])


def seal(fixture, component, old, manifest, gpu, out):
    M, D, E, A = map(load, (manifest, gpu, component, old))
    assert M['gamma_fixture_sha256'] == E['gamma_fixture_sha256'] == sha(fixture)
    assert D['stage_sha256'] == sha(manifest)
    assert M['prime'] == D['prime'] == P and M['trace_covector_square'] == 0
    mode=M.get('mode','diagonal')
    assert mode in ('diagonal','dense_null')
    diagonal = [DIAGONAL[i] if i==j==k else 0 for i,j,k in CUBIC]
    values=M.get('cubic_tensor_on_sorted_index_triples')
    if values is None:
        assert mode=='diagonal' and tuple(M['diagonal_cubic'])==DIAGONAL
        values=diagonal
    if mode=='diagonal':
        assert values==diagonal
    cv=dict(zip(CUBIC,values,strict=True))
    t=[sum(int(SIG[i])*cv[tuple(sorted((a,i,i)))] for i in range(N)) for a in range(N)]
    assert t==M['trace_covector'] and sum(int(SIG[i])*v*v for i,v in enumerate(t))==0
    assert M['trace_covector'] == [DIAGONAL[j]*int(SIG[j]) for j in range(N)]
    ranks=DENSE_RANKS if mode=='dense_null' else RANKS
    for k, rank in ranks.items():
        s, r = M['shapes'][k], D['cases'][k]
        assert (r['rank'], r['rows'], r['columns'], r['prime'], r['input_sha256']) == (
            rank, s['rows'], s['columns'], P, s['sha256'])
    null = next(a for a in E['chart_checks'] if a['p_squared'] == 0)
    nonnull = next(a for a in E['chart_checks'] if a['p_squared'] != 0)
    assert null['ordinary_euler_kernel_mod_gauge'][-1] == 128
    assert nonnull['ordinary_euler_kernel_mod_gauge'][-1] == 0
    assert null['ordinary_curvature_ranks'][-1] == nonnull['ordinary_curvature_ranks'][-1] == 320
    assert A['corrected_family']['top_3form_constant_coefficient_image_rank'] == 165
    assert ranks['form_and_q'] - ranks['form_gauge'] == 165
    assert 165 - ranks['flux'] == 45
    B = w2_on_three_forms(load(fixture)['gamma_columns'])
    data=dict(schema='11d-corrected-line-cubic-trace-reduction-v1',
          input_sha256={p.name:sha(p) for p in (fixture,component,old,manifest,gpu)},
          W_squared_injectivity_on_spinor_three_forms=B,
          trace_zero_curvature_image=0,
          anisotropic_trace_exact_joint_curvature_image_dimension=120,
          isotropic_nonzero_trace_full_coupled_curvature_image_dimension_interval=[120,248],
          isotropic_nonzero_trace_Rarita_bound=128,
          scope='Actual corrected line on cubic Gorenstein origin bases. The null-trace interval includes the reverse uncurled relation and is not an exact rank for every null-trace cubic.')
    prefix='diagonal_null_trace' if mode=='diagonal' else 'dense_null_trace'
    data.update({prefix+'_exact_curvature_rank_h_G_R':[0,120,0],
                 prefix+'_potential_classes':165,prefix+'_flat_nongauge_classes':45,
                 prefix+'_gpu_ranks':ranks})
    if mode=='dense_null':
        data['witnesses_generic_null_trace_fibre_ranks']=True
    write(out,data)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='mode',required=True)
    st=sub.add_parser('stage')
    st.add_argument('--dense-null', action='store_true')
    ve=sub.add_parser('seal')
    for name in ('fixture','out'):
        st.add_argument(name,type=Path)
    for name in ('fixture','component','old','manifest','gpu','out'):
        ve.add_argument(name,type=Path)
    args=ap.parse_args()
    if args.mode=='stage':
        stage(args.fixture,args.out,args.dense_null)
    else:
        seal(args.fixture,args.component,args.old,args.manifest,args.gpu,args.out)


if __name__=='__main__':
    main()
