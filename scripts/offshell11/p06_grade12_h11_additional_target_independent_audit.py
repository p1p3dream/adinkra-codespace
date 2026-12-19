#!/usr/bin/env python3
"""Independent five additional h11 target rows with 16-block exterior minors."""
from __future__ import annotations

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade12_h9_q1_target_independent_audit import masks, read, write
from p06_grade12_h5_necessary_independent_audit import nullspace, rref
from p06_grade12_h7_necessary_independent_audit import image_matrix, lift_vectors
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-formal-source-manifest.json'
PRIMARY = P06 / 'actual-image-curvature-fourform-grade12-h11-additional-source-dual-target-preflight.json'
FIRST_TWO = P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-target-independent-audit.json'
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H3 = P06 / 'actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-target-independent-audit.json'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-target-independent-audit.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-target-independent-audit.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_h9_block_rotor_independent'
CPP = ROOT / 'scripts/offshell11/p06_grade12_h9_block_rotor_independent.cpp'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-additional-target-independent-audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = (MANIFEST, PRIMARY, FIRST_TWO, FULL, H3, H5, H7, H9)
    manifest, primary, first_two, full, h3, h5, h7, h9 = [
        json.loads(path.read_text()) for path in paths]
    assert all(x['passed'] for x in (manifest, primary, first_two, full, h3, h5, h7, h9))
    assert len(primary['rows']) == 5
    entries = manifest['entries']
    assert len(entries) == 12 and [x['name'] for x in entries] == primary['source_names']
    grouped = defaultdict(list)
    for entry in entries:
        formal = read(ROOT / entry['formal_payload'], b'P06F14I1')
        assert len(formal) == entry['formal_support']
        grouped[(entry['formal_degree'], entry['radical_degree'])].append((entry['name'], formal))
    assert set(grouped) == {(16, 9), (12, 7), (8, 5), (4, 3)}
    # The two newly generated q6 formal sources are independently recovered
    # from their normalized cyclic payloads; the other ten were bound by the
    # previously audited h7 formal-source bridge.
    for copy in (1, 2):
        name = f'q6-theta24-20010-copy{copy}'
        cuda = P06 / f'actual-image-curvature-fourform-grade16-aux-20010-theta24-copy{copy}-cyclic-gpu.bin'
        positive = reconstruct(read(cuda, b'P06PSGH1'), 24, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        actual = next(source for _, source in grouped[(8, 5)] if _ == name)
        assert formal_from_theta(positive, 24) == actual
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
            prefix = ROOT / f'results/p06_grade12_h11_block_{inp}_d{degree}'
            input_path = Path(str(prefix) + '_input.bin')
            stage1 = Path(str(prefix) + '_n.bin')
            stage2_input = Path(str(prefix) + '_second_input.bin')
            stage2 = Path(str(prefix) + '_formal.bin')
            write(input_path, functional)
            original_prefix = f'actual-image-curvature-fourform-grade12-h11-additional-dual-{inp}-d{degree}'
            assert read(input_path, b'P06F14I1') == read(
                P06 / (original_prefix + '-input.bin'), b'P06F14I1')
            subprocess.run([str(EXE), str(input_path), str(FORWARD), str(stage1),
                            str(radical)], check=True, capture_output=True)
            first_dual = read(stage1, b'P06F14O1')
            assert first_dual == read(P06 / (original_prefix + f'-n{radical}.bin'), b'P06F14O1')
            write(stage2_input, first_dual)
            subprocess.run([str(EXE), str(stage2_input), str(INVERSE), str(stage2), '-1'],
                           check=True, capture_output=True)
            formal_dual = read(stage2, b'P06F14O1')
            assert formal_dual == read(P06 / (original_prefix + '-formal.bin'), b'P06F14O1')
            for name, source in grouped[(degree, radical)]:
                numerator = sum(value * formal_dual.get(mask, 0)
                                for mask, value in source.items())
                divisor = 2 * (1 << (degree // 2))
                assert numerator % divisor == 0
                values[name] = numerator // divisor
            counts[f'd{degree}n{radical}'] = [len(functional), len(first_dual), len(formal_dual)]
        assert values == row['source_values']
        output.append({'input': inp, 'output': out, 'source_values': values,
                       'functional_dual_supports': counts})
    names = full['ordered_columns']
    branches = {}
    for branch in ('plus', 'minus'):
        kernel = full['branches'][branch]['C_integer_kernel_basis']
        after_h1 = [vector for vector in kernel if vector[-3:] == [0, 0, 0]]
        after_h3 = lift_vectors(after_h1, nullspace(image_matrix(h3['rows'], names, after_h1)))
        after_h5 = lift_vectors(after_h3, nullspace(image_matrix(h5['rows'], names, after_h3)))
        after_h7 = lift_vectors(after_h5, nullspace(image_matrix(h7['rows'][:2], names, after_h5)))
        after_h9 = lift_vectors(after_h7, nullspace(image_matrix(h9['rows'], names, after_h7)))
        assert len(after_h9) == 12
        combined = first_two['rows'] + output
        projected = image_matrix(combined, names, after_h9)
        _, pivots = rref(projected)
        assert len(pivots) == 4 and pivots == [0, 3, 10, 11]
        four = [projected[i] for i in (1, 2, 4, 5)]
        _, four_pivots = rref(four)
        assert len(four_pivots) == 4
        branches[branch] = {'post_h9_dimension': 12,
                            'seven_selected_h11_raw_row_rank': 4,
                            'four_witness_rows': [[27031, 5739], [2452, 1641],
                                                  [46241, 45673], [6169, 5739]],
                            'witness_column_pivots': pivots}
    report = {'schema': 'p06-grade12-h11-additional-target-independent-audit-v1',
              'passed': True, 'primary_sha256': sha(PRIMARY),
              'independent_block_rotor_cpp_sha256': sha(CPP),
              'rows': output, 'branches': branches,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'scope': 'Independent exact five additional h11 raw target rows on twelve recurring source channels, including full block-rotor dictionary equality and new q6 cyclic formal source checks. Together with two prior rows, the tested raw target has rank4 on post-h9 12D residual. Ambient h10 correction and full selector remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
