#!/usr/bin/env python3
"""Full projected grade-three residual after certified grade-one/two corrections."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
INITIAL = BASE/'coupled_vector_320_t4_s1_grade3_full_defect_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade2_probe_exact_v1.json'
GRADE1 = BASE/'coupled_vector_320_t4_s1_grade1_full_v1.json'
GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_probe_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_full_residual_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
PRIOR_SCALE = 19


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    initial = json.loads(INITIAL.read_text())
    solution = json.loads(SOLUTION.read_text())
    grade1 = json.loads(GRADE1.read_text())
    grade2 = json.loads(GRADE2.read_text())
    assert all(item['passed'] for item in (initial, solution, grade1, grade2))
    assert grade1['nonzero_full_grade1_residual_keys'] == 0
    assert grade2['nonzero_full_grade2_residual_keys'] == 0
    scale = math.lcm(*(item['coefficient'][1] for item in solution['solution_terms']))
    assert scale == grade2['integer_multiplier_of_prior_grade2_residual'] == 1903
    initial_payload = ROOT/initial['payload']
    assert sha(initial_payload) == initial['payload_sha256']
    with gzip.open(initial_payload, 'rt') as handle:
        initial_rows = json.load(handle)['rows']
    out = defaultdict(lambda: [0, 0])
    initial_keys = 0
    for a, alpha, mask, re, im in initial_rows:
        if (mask & 0xffff).bit_count() == 3:
            out[a, alpha, mask] = [PRIOR_SCALE*scale*re,
                                    PRIOR_SCALE*scale*im]
            initial_keys += 1
    assert initial_keys > 0
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in rows]
               for ext, rows in old_actions.items()}
    bindings = {INITIAL, initial_payload, SOLUTION, GRADE1, GRADE2,
                phase_path, Path(__file__), Path(exact_source.__file__),
                Path(probe.__file__)}
    grouped = defaultdict(list)
    for item in solution['solution_terms']:
        k, branch, copy = item['channel']
        assert k == 3 and branch in ('36', '126')
        group = (branch, 0 if branch == '36' else 0 if copy < 5 else 5)
        weighted = scale*Fraction(*item['coefficient'])
        assert weighted.denominator == 1
        grouped[group].append((copy, weighted))
    source_keys = forward_records = selected_records = 0
    stats = []
    for (branch, start), terms in sorted(grouped.items()):
        stop = 15 if branch == '36' else start+5
        transport_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k3_{branch}_{start}_{stop}_v1.json'
        transport = json.loads(transport_path.read_text())
        assert transport['passed']
        transport_payload = ROOT/transport['payload']
        assert sha(transport_payload) == transport['payload_sha256']
        with gzip.open(transport_payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        indexed = [(transport['copies'].index(copy), value)
                   for copy, value in terms]
        records = exact_source.combine(rows, indexed)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                                    transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                if (target & 0xffff).bit_count() != 3:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in actions[ext][beta]:
                    forward_records += 1
                    re, im = prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
                    selected_records += 1
        stats.append({'branch': branch, 'start': start, 'stop': stop,
                      'terms': len(terms), 'source_keys': len(source),
                      'source_assembly_L1_bound': assembly_bound})
        bindings.update((transport_path, transport_payload))
        print('group', branch, start, stop, 'source', len(source),
              'full_grade3_keys', len(out), flush=True)
        del source
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    selected = json.loads(SELECTED.read_text())
    assert selected['passed'] and selected['integer_multiplier_of_initial_selected_defect'] == PRIOR_SCALE*scale
    selected_payload = ROOT/selected['payload']
    assert sha(selected_payload) == selected['payload_sha256']
    with gzip.open(selected_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    full_selected = [row for row in residual
                     if probe.probe_selected(row[0], row[1], row[2])]
    assert full_selected == selected_rows
    bindings.update((SELECTED, selected_payload))
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-full-residual-payload-v1',
                                 'integer_multiplier_of_initial_defect':
                                 PRIOR_SCALE*scale, 'rows': residual},
                                separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-grade3-full-residual-v1',
              'passed': True,
              'integer_multiplier_of_initial_defect': PRIOR_SCALE*scale,
              'initial_full_grade3_keys': initial_keys,
              'source_terms': len(solution['solution_terms']),
              'source_keys': source_keys, 'forward_records': forward_records,
              'full_grade3_forward_records': selected_records,
              'full_grade3_target_keys_visited': len(out),
              'nonzero_full_grade3_residual_keys': len(residual),
              'selected_grade3_restriction_matches_prior': True,
              'selected_grade3_nonzero_residual_keys': len(selected_rows),
              'full_grade3_zero': not residual,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full projected grade-three physical residual after full grade-one/two repairs. Further k3/k4 corrections and higher grades remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_grade3_zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
