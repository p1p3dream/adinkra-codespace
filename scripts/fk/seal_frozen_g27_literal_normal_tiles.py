#!/usr/bin/env python3
"""Check the actual grade-27 literal rank evidence and its normal-profile consequences."""

import argparse
from collections import Counter
from hashlib import sha256
from math import comb
import json
from pathlib import Path
import struct

from check_frozen_g27_cartan_rank_dimensions import V, S, actual_fock, exterior, orbit, prodchar, symmetric
from verify_descendant_prolongation_certificate import sha


def verify(results, reports, require_full, matrices=None):
    root = results/'physical-dual-typed-first-local-gauge-20261119'
    base = results/'physical-fk-pure-primitive-source-20261119'
    inputs = dict(clifford=base/'null-clifford-section-complete-fixture.json',
                  metric=base/'null-metric-clifford-fixture.json', plan=base/'strict-A3-formal-plan.bin')
    deps = dict(first=root/'frozen-source-first-weighted-normal-tiles.json',
                grade29=root/'frozen-null-g29-literal-normal-tiles-20261119'/'sealed.json',
                strict=root/'frozen-strict-normal-elementary-divisors.json',
                g23=root/'frozen-null-grade23-complete-ordinary-kernel.json',
                g27=root/'frozen-null-grade27-complete-ordinary-kernel.json',
                metric_triangle=root/'frozen-null-g27-metric-triangular.json',
                null_flat=root/'frozen-flat-A3-null-complete-kernel.json',
                flat_cartan=root/'frozen-flat-A3-null-cartan-exact.json')
    hashes = {k: sha(v) for k, v in inputs.items()}
    fock = Counter(actual_fock(json.loads(inputs['clifford'].read_text())).values())
    v, s = Counter(V), Counter(S)
    head = prodchar(prodchar(symmetric(V, 2), exterior(S, 2))+exterior(V, 2), fock)
    matter = prodchar(prodchar(exterior(V, 2), exterior(S, 2))+prodchar(exterior(V, 3)+v, s), fock)
    target = head + matter
    h1 = prodchar(prodchar(prodchar(v, s), exterior(S, 3)), fock)
    h3 = prodchar(prodchar(s, exterior(S, 4)), fock)
    expected = {w for w in target if w[0] >= w[1] >= w[2] >= w[3] >= 0}
    assert len(expected) == 61 and target.total() == 11244*256
    best = Counter()
    counts = Counter()
    for path in reports:
        report = json.loads(path.read_text())
        assert report['inputs'] == hashes
        prime = report['prime']
        assert prime == 257
        seen = set()
        for b in report['blocks']:
            w = tuple(b['doubled_weight'])
            assert w in expected and w not in seen
            seen.add(w)
            o = orbit(w)
            assert len(o) == b['orbit']
            assert all((target[z], head[z], h1[z], h3[z]) ==
                       (target[w], head[w], h1[w], h3[w]) for z in o)
            assert b['projection_rows'] == b['target_rows'] == target[w]
            assert b['exact_preceding_metric_and_C_prime_rows'] == head[w]
            assert head[w] <= b['H1_subset'] <= h1[w] and b['H3_complete_columns'] == h3[w]
            assert b['source_columns'] == b['H1_subset'] + h3[w]
            assert b['wire_format'] == 'FKRCOO01' and b['residue_matrix_sha256'] == b['packed_sha256']
            if matrices is not None:
                raw = (matrices/('w-'+'_'.join(map(str, w))+'.coo')).read_bytes()
                signature, nnz = struct.unpack_from('<8sQ', raw)
                assert signature == b'FKRCOO01' and nnz == b['nonzero_cells'] == (len(raw)-16)//8
                assert len(raw) == 16+8*nnz and sha256(raw).hexdigest() == b['packed_sha256']
            assert len(b['gpu']) == 1
            (g,) = b['gpu']
            rank = b['rank_lower_bound']
            assert (g['rows'], g['columns'], g['prime'], g['rank']) == (target[w], b['source_columns'], prime, rank)
            assert head[w] <= rank <= min(target[w], b['source_columns'])
            counts[w] += 1
            best[w] = max(best[w], rank)
    complete = all(best[w] == target[w] for w in expected)
    assert complete or not require_full, [(w, best[w], target[w]) for w in sorted(expected) if best[w] != target[w]]

    first, g29, strict, g23, g27, triangle, null_flat, flat_cartan = [json.loads(v.read_text()) for v in deps.values()]
    small, regular = 256, 65536
    assert strict['normal_exponent_two_or_higher_multiplicity'] == 0
    assert first['precursor_grade31_exact_rank'] == 81*regular
    assert g29['literal_grade29_precursor_rank_on_regular_PBW'] == (729+669)*regular
    h = lambda r: 45*comb(16, r)+9*comb(16, r+1)+comb(16, r+2)
    a = lambda r: 36*comb(16, r)+93*comb(16, r+1)+36*comb(16, r+2)
    flat = {r: null_flat['C_kernel_counts_per_active_coefficient'][str(r)] for r in (12, 14)}
    assert (flat[12], flat[14]) == (4004, 2145)
    for r, curv, dim_key in ((12, g23, 'minimal_active_Clifford_column'), (14, g27, 'minimal_active_clifford_column')):
        assert curv['grade'] == 2*r-1 and curv[dim_key] == small
        assert (h(r)+a(r)-flat[r])*small == curv['exact_curvature_rank']
    assert triangle['inputs'] == {k: hashes[k] for k in ('clifford', 'metric')}
    for boost, rows in ((-3, 1), (-1, 144)):
        block = triangle['triangular_blocks'][str(boost)]
        assert block['full_row_rank_verified'] and block['rank_lower_bound'] == block['rows'] == rows
    assert null_flat['cartan_receipt_sha256'] == sha(deps['flat_cartan'])
    d14 = next(b for b in flat_cartan['degrees'] if b['exterior_degree'] == 14)
    assert d14['rank_exact']
    cchar = prodchar(exterior(V, 2), exterior(S, 2))
    delta = Counter()
    seen = set()
    for b in d14['dominant_blocks']:
        o = orbit(b['Cartan_weight_doubled'])
        assert len(o) == b['Weyl_orbit'] and not (o & seen)
        assert b['ranks'][0] == b['ranks'][1] and all(cchar[u] == b['columns'] for u in o)
        for u in o:
            delta[u] = b['ranks'][0]
        seen.update(o)
    assert set(cchar) <= seen and delta.total() == 2175
    flat_by_weight = prodchar(cchar-delta, fock)
    assert flat_by_weight.total() == flat[14]*small
    before = first['independent_strict_target_capacities_and_actual_source_parity']
    assert all(before[str(g)]['literal_A3_target_per_active_coefficient'] ==
               before[str(g)]['metric_target_per_active_coefficient'] == 0 for g in (33, 35))
    assert h(14)+a(14)-target.total()//small == 145
    unit23, unit27 = [(h(r)+a(r)-flat[r])*regular for r in (12, 14)]
    assert unit27 == first['settled_previous_rank_prefix_beta_minus28_alpha_minus28']
    prev_full = g29['weighted_prefixes']['beta_minus28_alpha_minus36']
    assert prev_full == first['settled_rank_prefix_beta_minus28_alpha_minus32']
    literal_min = sum(len(orbit(w))*best[w] for w in expected)+145*small
    # A literal image of dimension r in a weight of capacity m has at least
    # r-(m-k) flat directions if the strict target loses k rows in that weight.
    flat_min = sum(len(orbit(w))*max(0, best[w]-(target[w]-flat_by_weight[w])) for w in expected)
    assert max(0, literal_min-g27['exact_curvature_rank']) <= flat_min <= flat[14]*small
    out = dict(schema='11d-frozen-source-grade27-literal-and-weighted-normal-v1',
               input_sha256={**hashes, **{k: sha(v) for k, v in deps.items()}},
               gpu_rank_reports_sha256={str(v.name): sha(v) for v in reports},
               target_Weyl_sectors=len(expected), tested_Weyl_sectors=len(counts),
               saturated_Weyl_sectors=sum(best[w] == target[w] for w in expected),
               all_literal_rows_reached=complete,
               literal_precursor_rank_lower_bound_minimal_active_column=literal_min,
               literal_precursor_rank_upper_bound_minimal_active_column=(h(14)+a(14))*small,
               flat_matter_reachable_at_fixed_metric_lower_bound_on_regular_PBW=flat_min*small,
               exponent_one_tile_27_to_23_lower_bound=flat_min*small,
               exponent_one_tile_27_to_23_upper_bound=flat[14]*regular,
               grade23_strict_capacity_per_active_coefficient=dict(metric=h(12), literal_matter=a(12), flat_matter=flat[12]))
    if complete:
        exponent1 = flat[14]*regular
        assert literal_min == 2915584 and flat_min*small == exponent1 == 140574720
        out.update(literal_grade27_precursor_rank_on_regular_PBW=literal_min*small,
                   exponent_one_tile_27_to_23=exponent1,
                   exponent_two_tiles={'31_to_23': 0}, exponent_three_tiles={'35_to_23': 0},
                   weighted_prefixes=dict(beta_minus24_alpha_minus24=unit23,
                                          beta_minus24_alpha_minus28=unit23+unit27+exponent1,
                                          beta_minus24_alpha_minus32=unit23+prev_full+exponent1,
                                          beta_minus24_alpha_minus36=unit23+prev_full+exponent1))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results', type=Path)
    ap.add_argument('gpu_ranks', type=Path, nargs='+')
    ap.add_argument('--require-full', action='store_true')
    ap.add_argument('--matrices', type=Path)
    a = ap.parse_args()
    print(json.dumps(verify(a.results, a.gpu_ranks, a.require_full, a.matrices), indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
