#!/usr/bin/env python3
"""Independent two-row h9 target replay on all fourteen source channels."""
from __future__ import annotations

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade12_h9_q1_target_independent_audit import masks, read, write
from p06_grade12_h5_necessary_independent_audit import nullspace
from p06_grade12_h7_necessary_independent_audit import image_matrix, lift_vectors
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FIRST = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
LATER = P06 / 'actual-image-curvature-fourform-grade12-h9-later-formal-sources.json'
PRIMARY = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-source-dual-target-preflight.json'
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H3 = P06 / 'actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-target-independent-audit.json'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-target-independent-audit.json'
Q1_AUDIT = P06 / 'actual-image-curvature-fourform-grade12-h9-q1-target-independent-audit.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_h9_block_rotor_independent'
CPP = ROOT / 'scripts/offshell11/p06_grade12_h9_block_rotor_independent.cpp'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-target-independent-audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = (FIRST, LATER, PRIMARY, FULL, H3, H5, H7, Q1_AUDIT)
    first, later, primary, full, h3, h5, h7, q1 = [json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (first, later, primary, full, h3, h5, h7, q1))
    entries = first['entries'] + later['entries']
    assert len(entries) == 14 and [x['name'] for x in entries] == primary['source_names']
    # Reconstruct every formal source from its original normalized cyclic
    # payload, rather than loading only the saved formal dictionary.
    grouped = defaultdict(list)
    for entry in entries:
        cuda = ROOT / entry['cuda_payload']
        positive = reconstruct(read(cuda, b'P06PSGH1'), entry['theta_degree'], -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, entry['theta_degree'])
        assert formal == read(ROOT / entry['formal_payload'], b'P06F14I1')
        radical = entry.get('radical_degree', entry.get('first_radical_degree'))
        grouped[(entry['formal_degree'], radical)].append((entry['name'], formal))
    assert set(grouped) == {(18, 9), (14, 7), (10, 5), (6, 3), (2, 1)}
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    output = []
    for row in primary['rows']:
        inp, out = row['input'], row['output']
        reverse = []
        for i, state in enumerate(states):
            for j in range(sizes[i]):
                idx = starts[i] + j
                if states[idx] != out:
                    continue
                raw = matrix[offsets[i] + j]
                assert raw % 256 == 0
                value = raw // 256 + (660 if idx == i else 0)
                if value:
                    reverse.append((state, value))
        assert sorted(reverse) == [tuple(x) for x in row['fhat_reverse_row']]
        values = {}
        counts = {}
        for degree, radical in sorted(grouped, reverse=True):
            functional = defaultdict(int)
            for state, right in right_q.right_charge_input(inp).items():
                for middle, left in reverse:
                    for word in masks(state, middle, degree):
                        functional[word] += right * left * fock.source_action(
                            state, fock.terms([(word, 1)])).get(middle, 0)
            functional = {key: value for key, value in functional.items() if value}
            prefix = ROOT / f'results/p06_grade12_h9_block14_{inp}_d{degree}'
            inp_path = Path(str(prefix) + '_input.bin')
            stage1 = Path(str(prefix) + '_n.bin')
            stage2_input = Path(str(prefix) + '_second_input.bin')
            stage2 = Path(str(prefix) + '_formal.bin')
            write(inp_path, functional)
            if degree == 18:
                original_prefix = f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}'
                saved_input = P06 / (original_prefix + '-input.bin')
                saved_stage1 = P06 / (original_prefix + '-n9.bin')
                saved_stage2 = P06 / (original_prefix + '-formal.bin')
            else:
                original_prefix = f'actual-image-curvature-fourform-grade12-h9-dual-{inp}-d{degree}'
                saved_input = P06 / (original_prefix + '-input.bin')
                saved_stage1 = P06 / (original_prefix + f'-n{radical}.bin')
                saved_stage2 = P06 / (original_prefix + '-formal.bin')
            assert read(inp_path, b'P06F14I1') == read(saved_input, b'P06F14I1')
            subprocess.run([str(EXE), str(inp_path), str(FORWARD), str(stage1),
                            str(radical)], check=True, capture_output=True)
            first_dual = read(stage1, b'P06F14O1')
            assert first_dual == read(saved_stage1, b'P06F14O1')
            write(stage2_input, first_dual)
            subprocess.run([str(EXE), str(stage2_input), str(INVERSE), str(stage2), '-1'],
                           check=True, capture_output=True)
            formal_dual = read(stage2, b'P06F14O1')
            assert formal_dual == read(saved_stage2, b'P06F14O1')
            for name, source in grouped[(degree, radical)]:
                numerator = sum(value * formal_dual.get(mask, 0)
                                for mask, value in source.items())
                divisor = 2 * (1 << (degree // 2))
                assert numerator % divisor == 0
                values[name] = numerator // divisor
            counts[f'd{degree}n{radical}'] = {
                'unit_functional_support': len(functional),
                'first_dual_support': len(first_dual),
                'formal_dual_support': len(formal_dual)}
        assert values == row['source_values']
        output.append({'input': inp, 'output': out, 'source_values': values,
                       'dual_counts': counts})
    names = full['ordered_columns']
    branches = {}
    for branch in ('plus', 'minus'):
        kernel = full['branches'][branch]['C_integer_kernel_basis']
        after_h1 = [vector for vector in kernel if vector[-3:] == [0, 0, 0]]
        assert len(after_h1) == 23
        after_h3 = lift_vectors(after_h1, nullspace(image_matrix(h3['rows'], names, after_h1)))
        after_h5 = lift_vectors(after_h3, nullspace(image_matrix(h5['rows'], names, after_h3)))
        after_h7 = lift_vectors(after_h5, nullspace(image_matrix(h7['rows'][:2], names, after_h5)))
        assert len(after_h7) == 14
        projected = image_matrix(output, names, after_h7)
        # This fixed 2x2 minor proves raw rank two, without asserting any
        # h8 correction obstruction.
        minor = projected[0][0] * projected[1][1] - projected[0][1] * projected[1][0]
        # The determinant depends on the chosen rational basis of the 14D
        # residual module. This audit uses sequential nullspace lifts rather
        # than the producer's integer normalization.
        assert minor == -424829308377445171200000
        branches[branch] = {'post_h7_dimension': 14,
                            'raw_h9_rank_lower_bound': 2,
                            'first_two_minor': str(minor)}
    report = {'schema': 'p06-grade12-h9-fourteen-target-independent-audit-v1',
              'passed': True, 'primary_sha256': sha(PRIMARY),
              'independent_rotor_cpp_sha256': sha(CPP),
              'rows': output, 'branches': branches,
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
              'scope': 'Independent exact fourteen-column two-row raw h9 target, full 16-block rotor dictionaries, cyclic-to-formal source reconstructions and post-h7 rational projection. Complete ambient h8 correction and selector inference remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
