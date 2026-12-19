#!/usr/bin/env python3
"""Audit saved final-axis coverage with no exterior or source computation."""
from pathlib import Path
import argparse
import json

from p05_full32_metric_d9_final80_coverage_dual import A,N,P,Q,F,T,SECTORS,OLD21111,fixed,fixed_q77


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('ledger', type=Path)
    ap.add_argument('dots', type=Path)
    x = ap.parse_args()
    o, d = map(A.load, [x.ledger, x.dots])
    a, q = fixed_q77()
    panel, _, carry, _ = fixed()
    w = a['final_schur_vector']
    dot = lambda u,v: sum(i*j for i,j in zip(u,v,strict=True)) % P
    assert w == q['residual_functional'] and all(w)
    ell = q['residual_offsets_on_triple']
    bottom = [ell[0],1,ell[1],ell[2]]
    assert w == [-dot(bottom,col) % P for col in
                  zip(*panel['old_row_elimination'],strict=True)] + bottom
    assert all((v+dot(q['residual_offsets_on_triple'],col)) % P == 0 for v,col in
               zip(q['q77_raw_triple'],zip(*q['known_natural_triple'],strict=True),strict=True))
    assert dot(q['q77_raw_triple'],q['saved_coefficients']) == 4498
    assert (q['q77_target_before_triple']-4498) % P == o['target_residue'] == 58748
    assert a['retained_unit79'] == o['unit79'] == 20923
    assert o['unit79']*o['target_residue'] % P == a['fixed_span_augmented_unit'] == 10444

    cache = {tuple(k):v for k,v in panel['raw_cache']}
    ids, ip, Tc, _ = N.top_system()
    top = [ids[i] for i in ip]
    ix = {k:i for i,k in enumerate(ids)}
    folded = {k:dot(w,v) for k,v in cache.items() if None not in v}
    corrected = {}
    for k,v in folded.items():
        if len(k)==5:
            corrected[k] = v
        elif k in ix and all(j in folded for i,j in enumerate(top) if Tc[i,ix[k]]):
            corrected[k] = (v-sum(int(Tc[i,ix[k]])*folded[j] for i,j in enumerate(top)
                                  if Tc[i,ix[k]])) % P
    rows = {tuple(v['id']):v for v in o['complete_raw_top_joins']}
    assert len(rows) == 91 and corrected == {k:v['corrected'] for k,v in rows.items()}
    assert all(v==0 for v in corrected.values())
    pivot = set(map(tuple, carry['carried_basis']['kernel_pivots']))
    assert len(pivot) == 34 and pivot <= rows.keys()
    ctl = o['cached_direct_control']
    assert ctl == rows[F,'31100',0,1]
    assert ctl['raw'] == 20310 and ctl['corrected'] == 0
    assert (9954*10626) % P == 20310
    assert (F,'31100',0,1,'full') not in rows

    a0 = Q.DOC/'p05_full32_metric_d9_genuine_pruned_sector_dual-20261203.json'
    assert N.W.digest(a0) == OLD21111
    a1 = a0.with_name(a0.stem+'-ledger.json')
    assert N.W.digest(a1) == A.load(a0)['ledger']
    norms = A.load(a1)['profiles'][0]['norm_units']
    vals = o['all_normalized_S_values']
    assert o['selected_block'] == list(SECTORS[1][:2]) and o['unread_pairs'] == 9
    assert len(vals) == len(norms) == 10
    for j,(v,n) in enumerate(zip(vals,norms,strict=True)):
        k = (T,'21111',0,j,'full')
        assert tuple(v['id']) == k and v['norm_inverse']*n % P == 1 and v['S'] == 0
        assert v['new'] is (j>0)
        if not j:
            assert k in pivot and corrected[k] == v['S']
        else:
            assert k not in corrected
    dots = {(i,j):c for i,j,c in d['left_packet_dots']}
    assert len(dots) == len(d['left_packet_dots']) == o['fused_progress']['nonzero_dots'] == 957
    assert N.W.digest(x.dots) == o['left_dot_digest']
    l = o['literal_branch']
    assert l['compared_nonzero'] and l['root_path'] == [4]
    assert l['literal_packet_dots'] == [[j,dots.get((l['node'],j),0)] for j,_ in l['literal_packet_dots']]
    assert o['right']['sampled_literal_right_coefficients'] == 128
    assert sum(o['meter'].values()) == o['charged'] == 7953119 < Q.CAP
    assert o['selected_block_modular_zero_only'] and 'unit80' not in o and 'blocker' not in o
    result = dict(schema='p05-d9-final80-coverage-dual-audit-v1', prime=P,
                  unit79=20923, residual=58748, fixed_span_augmented_unit=10444,
                  current_80_minor=False, next_panel_started=False,
                  cache_complete_raw_top_joins=len(rows), cached_direct_control=ctl,
                  selected=o['selected_block'], normalized_S=[v['S'] for v in vals], new_columns=9,
                  recomputed_cached_pivot_S=vals[0]['S'], norm_units=norms,
                  moves=o['charged'], cap=Q.CAP, literal_dot_pairs=len(l['literal_packet_dots']),
                  right_checked_coefficients=128, contraction_sha256=N.W.digest(
                    Path(__file__).with_name('p05_full32_metric_d9_final80_coverage_dual.py')),
                  ledger=N.W.digest(x.ledger), dots=N.W.digest(x.dots),
                  distinct_next_id=(F,'31100',0,1,'full'),
                  both_31110_left_seeds_parked=True, modular_block_zero_only=True,
                  full_image_open=True)
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
