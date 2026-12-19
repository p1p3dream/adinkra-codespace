#!/usr/bin/env python3
"""Exact all-row nine-column grade12 geometric GPU calibration rank."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
RUN = P06 / 'curvature-fourform-grade12-geometric-stream-v1'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-geometric-manifest.json'
CYCLIC = P06 / 'actual-image-curvature-fourform-grade12-geometric-cyclic-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-geometric-stream-rank.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    cyclic = json.loads(CYCLIC.read_text())
    assert manifest['passed'] and manifest['complete_regular_source_dimension'] == 29
    assert cyclic['passed'] and cyclic['input_sha256'][str(MANIFEST.relative_to(ROOT))] == sha(MANIFEST)
    entries = manifest['geometric_calibration_columns']
    assert len(entries) == 9
    columns = []
    modes = {}
    reports = {}
    for entry in entries:
        name, degree = entry['name'], entry['formal_degree']
        primary = RUN / f'{name}.bin'
        report_path = RUN / f'{name}.json'
        report = json.loads(report_path.read_text())
        assert report['passed'] and report['source_grade'] == degree
        assert report['matrix_cells'] == report['matrix_checks'] == 1639960
        columns.append(sparse(primary, degree))
        primary_hash = sha(primary)
        mode_hashes = {}
        for mode in ('replay', 'memcheck', 'synccheck'):
            binary = RUN / f'{name}-{mode}.bin'
            mode_report = RUN / f'{name}-{mode}.json'
            assert sha(binary) == primary_hash and sha(mode_report) == sha(report_path)
            if mode in ('memcheck', 'synccheck'):
                assert (RUN / f'{name}-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
            mode_hashes[mode] = sha(binary)
        mutant = RUN / f'{name}-mutation.bin'
        mutant_report = json.loads((RUN / f'{name}-mutation.json').read_text())
        assert mutant_report['passed'] and mutant_report['source_grade'] == degree
        assert sha(mutant) != primary_hash
        modes[name] = {'primary_sha256': primary_hash,
                       'four_mode_identity': mode_hashes,
                       'mutation_sha256': sha(mutant)}
        reports[name] = {'image_nonzero': report['image_nonzero'],
                         'membership_nonzero': report['membership_nonzero'],
                         'mutation_membership_nonzero': mutant_report['membership_nonzero']}
    branches = {}
    for branch, operator in (('plus', 1), ('minus', 2)):
        rank, witnesses, row_count = exact_rank(columns, (operator, 3))
        kernel = nullspace([entry['row'] for entry in witnesses], 9)
        assert len(kernel) == 9-rank
        assert all(sum(row[i]*vector[i] for i in range(9)) == 0
                   for _, _, row in all_rows(columns, (operator, 3)) for vector in kernel)
        joined_rank, joined_witnesses, joined_rows = exact_rank(columns, (operator, 3, 0))
        branches[branch] = {'constraint_rank': rank,
                            'constraint_nullity': 9-rank,
                            'constraint_witnesses': witnesses,
                            'constraint_rows_checked': row_count,
                            'integer_kernel_basis': kernel,
                            'constraint_plus_image_rank': joined_rank,
                            'image_rank_on_constraint_kernel': joined_rank-rank,
                            'image_witnesses': joined_witnesses[rank:],
                            'constraint_plus_image_rows_checked': joined_rows}
    receipt = {'schema': 'p06-grade12-geometric-stream-rank-v1',
               'passed': True, 'complete_grade12': False,
               'ordered_columns': [entry['name'] for entry in entries],
               'source_family_dimension': 29,
               'manifest_sha256': sha(MANIFEST),
               'cyclic_audit_sha256': sha(CYCLIC),
               'modes': modes, 'reports': reports, 'branches': branches,
               'scope': 'Exact all-row C_sigma/Fhat rank on nine geometric regular descendants at p=z longitudinal120. Twenty nongeometric channels remain. No complete grade12 constrained kernel, null selector or universal inference.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))
    for branch, item in branches.items():
        print(branch, item['constraint_rank'], item['constraint_nullity'],
              item['image_rank_on_constraint_kernel'], item['constraint_rows_checked'])


if __name__ == '__main__':
    main()
