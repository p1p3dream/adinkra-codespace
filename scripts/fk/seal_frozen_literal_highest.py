#!/usr/bin/env python3
"""Audit characteristic-zero rank bounds from literal null highest-weight GPU evidence."""

import argparse
from collections import Counter
import json
from math import comb
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import V, S, ZERO, actual_fock, exterior, orbit, prodchar, symmetric
from check_frozen_null_socle_source_preimage import PLAN_SHA
from classify_frozen_g27_cartan_deficit import dimension
from frozen_spin9_extremal import hw_mults
from verify_descendant_prolongation_certificate import sha


def target_chars(r, f):
    v = Counter(V)
    metric = prodchar(symmetric(V,2), exterior(S,16-r))+prodchar(v, exterior(S,15-r))+exterior(S,14-r)
    c3 = prodchar(exterior(V,3)+v, exterior(S,15-r))+prodchar(exterior(V,2), exterior(S,14-r))
    low = prodchar(exterior(V,2), exterior(S,16-r))
    return prodchar(metric+c3+low, f), low


def inventory(results, grade, reports, full=False, staged=None):
    assert grade in (25, 23, 21, 19, 17, 15, 13, 11)
    r = (grade+1)//2
    base = results/'physical-fk-pure-primitive-source-20261119'
    deps = results/'physical-dual-typed-first-local-gauge-20261119'
    fixtures = dict(clifford=base/'null-clifford-section-complete-fixture.json',
                    metric=base/'null-metric-clifford-fixture.json', plan=base/'strict-A3-formal-plan.bin')
    dig = {k: sha(v) for k, v in fixtures.items()}
    assert dig['plan'] == PLAN_SHA
    fock = Counter(actual_fock(json.loads(fixtures['clifford'].read_text())).values())
    targets, c = target_chars(r,fock)
    expected = hw_mults(targets)
    capacity = sum(dimension(w)*n for w,n in expected.items())
    h = 45*comb(16,r)+9*comb(16,r+1)+comb(16,r+2)
    a = 36*comb(16,r)+93*comb(16,r+1)+36*comb(16,r+2)
    assert capacity == targets.total() == 256*(h+a)
    sources = []
    for j in range(15-r,19-r):
        b = Counter(S) if j in (15-r,18-r) else prodchar(Counter(V),Counter(S))
        sources.append(prodchar(prodchar(b,exterior(S,j)),fock))
    total_source_hw = Counter(hw_mults(sum(sources,Counter())))

    receipt_paths = dict(flat_cartan=deps/'frozen-flat-A3-null-cartan-exact.json',
                         flat_target=deps/'frozen-flat-A3-null-complete-kernel.json')
    flat = json.loads(receipt_paths['flat_target'].read_text())
    assert flat['cartan_receipt_sha256'] == sha(receipt_paths['flat_cartan'])
    delta = next(x for x in json.loads(receipt_paths['flat_cartan'].read_text())['degrees']
                 if x['exterior_degree'] == max(r,11))
    assert delta['rank_exact']
    image, seen = Counter(), set()
    for b in delta['dominant_blocks']:
        o = orbit(b['Cartan_weight_doubled'])
        assert len(o) == b['Weyl_orbit'] and not (o & seen)
        assert b['ranks'][0] == b['ranks'][1]
        if r>=11:
            assert all(c[u] == b['columns'] for u in o)
        for w in o:
            image[w] = b['ranks'][0]
        seen.update(o)
    assert image.total() == delta['rank_lower_bound']
    if r>=11:
        assert set(c) <= seen
        flat_c = prodchar(c-image,fock)
    else:
        assert delta['rank_lower_bound'] == delta['columns'] and flat['lower_grade_proof'] == 'injectivity at exterior degree 11 plus right exterior multiplication'
        flat_c = Counter()
    flat_hw = Counter(hw_mults(flat_c))
    flat_count = flat['C_kernel_counts_per_active_coefficient'][str(r)]
    assert flat_c.total() == 256*flat_count
    assert all(expected[w] >= n for w,n in flat_hw.items())
    old_curv = None
    if grade in (25,23):
        receipt_paths['ordinary_curvature'] = deps/f'frozen-null-grade{grade}-complete-ordinary-kernel.json'
        old_curv = json.loads(receipt_paths['ordinary_curvature'].read_text())['exact_curvature_rank']
        assert old_curv == capacity-flat_c.total()

    ranks = Counter()
    tested = set()
    report_digests = {}
    for path in reports:
        report = json.loads(path.read_text())
        assert report['source_grade'] == grade and report['prime'] == 257 and report['inputs'] == dig
        seen = set()
        for b in report['blocks']:
            assert not b.get('includes_artificial_target_probes')
            w = tuple(b['doubled_highest_weight'])
            assert w in expected and w not in seen
            assert b['irrep_dimension'] == dimension(w)
            assert b['literal_precursor_no_curvature_rows']
            assert b['highest_weight_joint_target_ceiling'] == expected[w]
            m, n = targets[w], b['sampled_source_count']
            assert b['raw_target_with_redundant_U'] == m and n > 0
            counts = b['sampled_columns_by_boost']
            assert n == sum(counts) and len(counts) == len(sources)
            assert all(0 <= x <= source[w] for x,source in zip(counts,sources,strict=True))
            assert b['independent_assembly_checks'] == sum(bool(x) for x in counts)
            assert b['all_simple_raising_residuals_verified']
            P, G = b['GPU_projector'], b['GPU_rank']
            assert (P['rows'],P['columns'],P['simple_raising_residual']) == (m,n,0)
            rank = b['joint_rank_lower_bound']
            assert (G['rows'],G['columns'],G['prime'],G['rank']) == (n,m,257,rank)
            if b.get('separate_projection_transfer_and_reload_eliminated'):
                top = b.get('independent_structural_cap_override',expected[w])
                # A solver stop cap can only weaken a rank lower bound.
                # The calculated upper bounds below are independent of it.
                assert 0 < top <= expected[w]
                assert G['structural_rank_cap'] == min(n,m,top)
                assert G['resident_input_bytes'] == 2*m*n and not G['projected_matrix_exported']
                sketch_rows = G.get('sketch_rows',0)
                sketch_rank = G.get('sketch_rank',-1)
                if sketch_rows:
                    assert 0 <= sketch_rank <= rank and G['structural_rank_cap'] <= sketch_rows < m
                else:
                    assert sketch_rank == -1
            assert 0 <= rank <= min(n,expected[w],total_source_hw[w])
            if staged is not None:
                where = staged/('w-'+'_'.join(map(str,w)))
                assert sha(where/'input.bin') == b['input_sha256'] and sha(where/'plan.bin') == b['plan_sha256']
                assert (where/'input.bin').stat().st_size == 2*m*n
            tested.add(w)
            seen.add(w)
            ranks[w] = max(ranks[w],rank)
        key = f'{len(report_digests)}:{path.name}'
        report_digests[key] = sha(path)
    raw_reached = sum(ranks[w]*dimension(w) for w in expected)
    reached = raw_reached
    flat_lo = sum(dimension(w)*max(0,ranks[w]-expected[w]+flat_hw[w]) for w in expected)
    assert 0 <= flat_lo <= flat_c.total()
    if old_curv is not None:
        # Independently reaching all strict output rows proves this lower bound
        # on the same literal precursor image, even before its own probes.
        assert flat_lo >= max(0,reached-old_curv)
        reached = max(reached,old_curv+flat_lo)
    ceiling = sum(dimension(w)*min(n,total_source_hw[w]) for w,n in expected.items())
    assert reached <= ceiling <= capacity
    saturated = reached == capacity
    assert not full or saturated, [(w,ranks[w],n) for w,n in expected.items() if ranks[w] != n]
    result = dict(schema='11d-frozen-null-literal-highest-rank-audit-v1',grade=grade,
                  input_sha256={**dig,**{k:sha(v) for k,v in receipt_paths.items()}},
                  gpu_report_sha256=report_digests, independent_highest_weights=len(expected),
                  tested_highest_weights=len(tested),
                  saturated_highest_weights=sum(ranks[w] == n for w,n in expected.items()),
                  literal_highest_weight_GPU_rank_lower_bound_minimal_active_column=raw_reached,
                  rank_lower_bound_minimal_active_column=reached, rank_upper_bound_minimal_active_column=ceiling,
                  full_literal_target_dimension_minimal_active_column=capacity, all_literal_rows_reached=saturated,
                  reachable_flat_matter_rank_lower_bound_regular_PBW=flat_lo*256,
                  reachable_flat_matter_rank_upper_bound_regular_PBW=flat_count*65536,
                  literal_metric_and_A3_dimensions_per_active_coefficient=[h,a])
    if saturated:
        assert flat_lo == flat_count*256 and reached == ceiling == capacity
        result.update(literal_precursor_exact_rank_regular_PBW=capacity*256)
        if not flat_count:
            result['strict_ordinary_curvature_rank_exact_regular_PBW'] = capacity*256
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('reports',nargs='+',type=Path)
    ap.add_argument('--grade',type=int,choices=(25,23,21,19,17,15,13,11),required=True)
    ap.add_argument('--stage',type=Path)
    ap.add_argument('--require-full',action='store_true')
    a=ap.parse_args()
    print(json.dumps(inventory(a.results,a.grade,a.reports,a.require_full,a.stage),indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
