#!/usr/bin/env python3
"""Four exact Spin(9) highest channels in physical128 tensor radical Λ³16."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_highest.json'
TARGET = (2, 2, 2, 0)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_sign(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i + 1, len(items))) & 1 else 1


def main():
    gamma = spin.read_gamma()
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phases = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    columns = [(vector, spinor, radial)
               for vector in range(9) for spinor in range(16)
               for radial in itertools.combinations(range(16), 3)
               if tuple(spin.vw(vector)[i] + spin.sw(spinor)[i] +
                        sum(spin.sw(r)[i] for r in radial) for i in range(4)) == TARGET]
    if len(columns) != 426:
        raise AssertionError('highest-weight column count')
    rows = defaultdict(dict)
    for column, (vector, spinor_index, radial) in enumerate(columns):
        for root in range(4):
            moved = spin.vector_raise(vector, root)
            if moved is not None:
                new, coefficient = moved
                add(rows, ('raise', root, new, spinor_index, radial), column, coefficient)
            moved = spin.spin_raise(spinor_index, root)
            if moved is not None:
                add(rows, ('raise', root, vector, moved, radial), column, 1)
            for slot, old in enumerate(radial):
                moved = spin.spin_raise(old, root)
                if moved is None:
                    continue
                changed = radial[:slot] + (moved,) + radial[slot + 1:]
                sign = wedge_sign(changed)
                if sign:
                    add(rows, ('raise', root, vector, spinor_index, tuple(sorted(changed))),
                        column, sign)
        for output in range(16):
            value = gamma[spin.PHYSICAL_GAMMA_INDEX[vector]][output][spinor_index]
            add(rows, ('gamma_trace', output, radial), column,
                value * phases[spinor_index] * phases[output])
    rank, basis = exact_kernel(rows, len(columns))
    if len(basis) != 4 or rank != 422:
        raise AssertionError(f'four-copy highest kernel {rank,len(basis)}')
    for vector in basis:
        if any(sum(value * vector[column] for column, value in row.items())
               for row in rows.values()):
            raise AssertionError('exact highest residual')
    report = {
        'schema': 'direct-splitting-fourform330-d1-84p-n3-highest-v1',
        'passed': True, 'target_doubled_highest': TARGET,
        'weight_columns': len(columns), 'raising_and_gamma_trace_rows': len(rows),
        'rank': rank, 'multiplicity': len(basis),
        'basis': [[[v, a, list(radial), coefficient]
                   for (v, a, radial), coefficient in zip(columns, vector) if coefficient]
                  for vector in basis],
        'bindings': {str(phase_path.relative_to(ROOT)): sha(phase_path)},
        'boundary': 'Abstract four-copy highest basis only. It has not been lowered to a complete 84p external contraction, physically joined, screened against C_sigma, or acted on by Γ4D/Fhat. No constrained scalar or head verdict.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(columns), 'rank': rank, 'multiplicity': len(basis),
                      'supports': [len(v) for v in report['basis']]}))


if __name__ == '__main__':
    main()
