#!/usr/bin/env python3
"""Exact all-input h11 raw target on two source-coordinate generators."""
from __future__ import annotations

import gc
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h5_post_h13_global_target_rank import (
    ROOT, P06, PATHS, residual_basis, fhat_charge_six_edges,
    right_preimages, UNIT_OPTIONS,
)
from p06_grade12_h7_post_h5_global_target_identity import (
    local_matrices, split_to_unit, target_map,
)

MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-formal-source-manifest.json'
CALIBRATION = P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-source-dual-target-preflight.json'
FWD = P06 / 'actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-post-h9-global-target-probe.json'
ACTIVE = (
    'q2-theta16-00010', 'q2-theta16-00010-extra', 'q2-theta16-10100',
    'q4-theta20-00010', 'q6-theta24-00010', 'q8-theta28-00010',
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coordinate_generators(data: dict, names: list[str], branch: str) -> tuple[list[list[int]], int]:
    _, basis = residual_basis(data, branch)
    assert len(basis) == 5
    v0, v2 = basis[0], basis[2]
    multiple = 9 if branch == 'plus' else 1
    v3 = [basis[1][i] + multiple * basis[3][i] for i in range(len(names))]
    assert all(v3[names.index(n)] * v0[names.index(ACTIVE[0])] ==
               v0[names.index(n)] * v3[names.index(ACTIVE[0])]
               for n in ACTIVE)
    return [v0, v2], multiple


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    calibration = json.loads(CALIBRATION.read_text())
    assert manifest['passed'] and calibration['passed']
    if H9.exists():
        assert json.loads(H9.read_text())['passed']
    entries = {e['name']: e for e in manifest['entries']}
    assert set(ACTIVE) <= set(entries)
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    names, _ = residual_basis(data, 'plus')
    forward, inverse = local_matrices(FWD), local_matrices(UNIT_OPTIONS)
    fhat = [(i, row) for i, row in enumerate(fhat_charge_six_edges()) if row]
    assert len(fhat) == 240
    preimages = right_preimages()
    formal = {}
    inputs = [MANIFEST, CALIBRATION, FWD, UNIT_OPTIONS, fock.PBW, *PATHS.values()]
    for name in ACTIVE:
        entry = entries[name]
        path = ROOT / entry['formal_payload']
        assert sha(path) == entry['formal_payload_sha256']
        formal[name] = read(path, b'P06F14I1')
        inputs.append(path)
    branches = {}
    for branch in ('plus', 'minus'):
        generators, multiple = coordinate_generators(data, names, branch)
        branch_report = []
        for index, vector in enumerate(generators):
            complete: dict[tuple[int, int], int] = defaultdict(int)
            per_degree = []
            for degree in (16, 12, 8, 4):
                sector = [n for n in ACTIVE if entries[n]['formal_degree'] == degree]
                assert sector
                radical = entries[sector[0]]['radical_degree']
                assert all(entries[n]['radical_degree'] == radical for n in sector)
                combined = defaultdict(int)
                for name in sector:
                    coefficient = vector[names.index(name)] * (512 // (2 * (1 << (degree // 2))))
                    if not coefficient:
                        continue
                    for mask, value in formal[name].items():
                        combined[mask] += coefficient * value
                combined = {mask: value for mask, value in combined.items() if value}
                if not combined:
                    continue
                rotated, groups1 = split_to_unit(combined, forward)
                split = {mask: value for mask, value in rotated.items()
                         if (mask & 65535).bit_count() == radical}
                del rotated
                gc.collect()
                unit, groups2 = split_to_unit(split, inverse)
                del split
                gc.collect()
                image, hits = target_map(unit, fhat, preimages)
                per_degree.append({'degree': degree, 'formal_support': len(combined),
                                   'first_pair_groups': groups1, 'second_pair_groups': groups2,
                                   'unit_support': len(unit), 'target_support': len(image),
                                   'source_actions_reaching_charge_six': hits})
                del unit
                for cell, value in image.items():
                    complete[cell] += value
                del image
                gc.collect()
                print(branch, index, degree, per_degree[-1], flush=True)
            complete = {cell: value for cell, value in complete.items() if value}
            for row in calibration['rows']:
                cell = row['input'], row['output']
                expected = 512 * sum(vector[names.index(name)] * row['source_values'][name]
                                     for name in ACTIVE)
                assert complete.get(cell, 0) == expected, (branch, index, cell,
                                                           complete.get(cell, 0), expected)
            witness = next(iter(sorted(complete.items())), None)
            branch_report.append({'generator': index, 'per_degree': per_degree,
                                  'target_support': len(complete),
                                  'first_target_cell': ([*witness[0], str(witness[1])]
                                                        if witness else None)})
            print(branch, index, 'complete', len(complete), witness, flush=True)
        branches[branch] = {'third_residual_generator_source_multiple': multiple,
                            'generators': branch_report}
    report = {'schema': 'p06-grade12-h11-post-h9-global-target-probe-v1',
              'passed': True, 'branches': branches,
              'literal_fock_inputs_exhausted': 65536,
              'active_formal_channels': list(ACTIVE),
              'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                               for path in sorted(set(inputs))},
              'scope': ('Exact all-input raw h11 target on two source-coordinate '
                        'generators of the post-h9 necessary three-plane; the third '
                        'generator is source-proportional to the first. No ambient '
                        'h10 correction or selector inference.')}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print('receipt', sha(OUT))


if __name__ == '__main__':
    main()
