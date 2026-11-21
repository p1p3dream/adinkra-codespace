#!/usr/bin/env python3
"""Full-coordinate replay of the selected pure-fourth mixed image representation."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import p06_grade24_h3_type768_physical_source as adapter

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s4_k9_joint_exact_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s4_defect_full_v1.json'
VECTOR = BASE/'coupled_vector_320_theta10_vector_descent_k9_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_mixed_full_replay_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
SCALE = 10


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def combine(records_by_copy, weighted_copies):
    """Combine copies before physical transport to reduce action count."""
    out = [defaultdict(Fraction) for _ in records_by_copy]
    for i, row in enumerate(records_by_copy):
        for copy, coefficient in weighted_copies:
            for radical, active, numerator, denominator in row[copy]:
                out[i][tuple(radical), tuple(active)] += coefficient*Fraction(numerator, denominator)
    return [[[list(radical), list(active), value.numerator, value.denominator]
             for (radical, active), value in sorted(row.items()) if value]
            for row in out]


def exact_source_column(records, exts, transformed, spinor):
    """Integer Gaussian source assembly, avoiding floating accumulation."""
    ext_index = {ext: i for i, ext in enumerate(exts)}
    out = defaultdict(lambda: [0, 0])
    term_l1 = 0
    for ext in exts:
        paired, metric = old.inverse_form_metric(ext)
        source_rows = records[ext_index[paired]]
        forms = [(form, old.gaussian(complex(value)))
                 for form, value in transformed[ext].items()]
        for radical, active, numerator, denominator in source_rows:
            assert denominator == 1
            mapped = [spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels = tuple(i for i, _ in mapped)
            orientation = old.sign(labels)
            assert orientation
            mask = sum(1 << i for i in labels)
            pair = (metric*numerator*orientation, 0)
            for _, value in mapped:
                pair = prior.mul(pair, old.gaussian(complex(*value)))
            for form, external in forms:
                re, im = prior.mul(pair, external)
                slot = out[form, mask]
                slot[0] += re
                slot[1] += im
                term_l1 += abs(re)+abs(im)
    source = {key: tuple(value) for key, value in out.items()
              if value[0] or value[1]}
    return source, term_l1


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    defect = json.loads(DEFECT.read_text())
    vector = json.loads(VECTOR.read_text())
    assert all(x['passed'] for x in (solution, defect, vector))
    assert solution['exact_selected_residual_nonzero'] == 0
    defect_payload = ROOT/defect['payload']
    vector_payload = ROOT/vector['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    assert sha(vector_payload) == vector['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    with gzip.open(vector_payload, 'rt') as handle:
        vector_rows = json.load(handle)['rows']
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in defect_rows:
        out[a, alpha, mask] = [-SCALE*re, -SCALE*im]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = prior.scalar.frame()
    spinor = old.spinor_maps(g, c, phase, prior.cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = prior.sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[axis] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha, beta]] for beta in range(32)]
    action_pairs = {ext: [[(a, alpha, old.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in old_actions.items()}
    action_pairs.update({ext: [[(a, alpha, old.gaussian(value))
                                for a, alpha, value in row] for row in rows]
                         for ext, rows in vector_actions.items()})
    test_exts = [(i,) for i in range(9)]
    test_transformed = {ext: {2+axis: value
                             for axis, value in adapter.vector_numerators(ext[0])}
                        for ext in test_exts}
    test_records = [row[0] for row in vector_rows]
    exact_test, _ = exact_source_column(test_records, test_exts,
                                        test_transformed, spinor)
    legacy_test = old.source_column(test_records, test_exts,
                                    test_transformed, spinor)
    assert set(exact_test) == set(legacy_test)
    assert all(exact_test[key] == old.gaussian(value)
               for key, value in legacy_test.items())
    grouped = defaultdict(list)
    for item in solution['solution_terms']:
        label = item['channel']
        grouped[label[0], label[1], label[2]].append(item)
    assert set(grouped) == {('old', 8, '84p'), ('old', 9, '36'),
                            ('old', 9, '126'), ('vector9', 9, 0)}
    source_records = forward_records = 0
    source_stats = []
    bindings = [SOLUTION, DEFECT, defect_payload, VECTOR, vector_payload,
                phase_path, Path(__file__)]
    for (kind, k, branch), terms in sorted(grouped.items()):
        weighted = [(item['channel'][3] if kind == 'old' else item['channel'][2],
                     SCALE*Fraction(*item['coefficient']))
                    for item in terms]
        if kind == 'old':
            label = branch[:2] if branch.startswith('84') else branch
            count = {8: {'84': 13}, 9: {'36': 3, '126': 4}}[k][label]
            transport_path = BASE/f'coupled_vector_320_t4_theta10_old_transport_k{k}_{label}_0_{count}_v1.json'
            transport = json.loads(transport_path.read_text())
            assert transport['passed']
            payload_path = ROOT/transport['payload']
            assert sha(payload_path) == transport['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                records_by_copy = json.load(handle)['rows']
            copy_index = {copy: i for i, copy in enumerate(transport['copies'])}
            weighted = [(copy_index[copy], value) for copy, value in weighted]
            records = combine(records_by_copy, weighted)
            exts = list(itertools.combinations(range(9), prior.lower.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            bindings.extend((transport_path, payload_path))
        else:
            assert k == 9 and branch == 0 and len(terms) == 1
            records = combine(vector_rows, weighted)
            exts = [(i,) for i in range(9)]
            transformed = {ext: {2+axis: value
                                 for axis, value in adapter.vector_numerators(ext[0])}
                           for ext in exts}
        source, assembly_bound = exact_source_column(records, exts,
                                                     transformed, spinor)
        source_l1 = sum(abs(re)+abs(im) for re, im in source.values())
        assert source_l1 <= assembly_bound
        source_records += len(source)
        for (ext, mask), value in source.items():
            source_pair = value
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in action_pairs[ext][beta]:
                    forward_records += 1
                    re, im = prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
        source_stats.append({'kind': kind, 'grade': k, 'branch': branch,
                             'merged_terms': len(terms), 'source_keys': len(source),
                             'source_L1_bound': source_l1,
                             'source_assembly_L1_bound': assembly_bound})
        print('group', kind, k, branch, 'source', len(source),
              'visited', len(out), flush=True)
        del source
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in residual)
    assert set(grades) <= {7, 8, 9}
    assert grades.get(9, 0) == 0
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-mixed-full-replay-payload-v1',
                                 'integer_scale_multiplier': SCALE,
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-mixed-full-replay-v1',
              'passed': True, 'integer_scale_multiplier': SCALE,
              'source_terms': len(solution['solution_terms']),
              'merged_groups': len(grouped), 'source_records': source_records,
              'forward_records': forward_records,
              'full_target_coordinate_keys_visited': len(out),
              'full_residual_nonzero_keys': len(residual),
              'full_residual_nonzero_by_radical_grade': dict(sorted(grades.items())),
              'exact_integer_target_accumulation': True,
              'exact_integer_source_assembly': True,
              'exact_source_regression_vector_copy0_keys': len(exact_test),
              'source_stats': source_stats,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in set(bindings)},
              'boundary': 'Full-coordinate pure t4 s4 test for one selected-derived correction. A nonzero residual does not exclude other theta-ten corrections or changed lower-order representatives; other fourth coefficients, source/physical gates and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero': len(residual), 'grades': dict(sorted(grades.items()))},
                     sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
