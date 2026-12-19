#!/usr/bin/env python3
"""Exact all-input h9 raw target rank on the grade12 post-h5 four-plane."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

from p06_grade14_h8_q1_dual_target_probe import read, write
from p06_grade12_h5_post_h13_global_target_rank import (
    ROOT, P06, PATHS, residual_basis, fhat_charge_six_edges, right_preimages,
    UNIT_OPTIONS,
)
from p06_grade12_h7_post_h5_global_target_identity import (
    local_matrices, split_to_unit, target_map, write_target, rank,
)
import p06_grade24_h3_f1_probe as fock

FIRST = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
LATER = P06 / 'actual-image-curvature-fourform-grade12-h9-later-formal-sources.json'
CALIBRATION = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-source-dual-target-preflight.json'
FWD = P06 / 'actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json'
F6 = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-global-target-rank.json'
SOURCES = (
    'q1-theta14-00100', 'q1-theta14-00100-extra',
    'q3-theta18-00100', 'q3-theta18-00100-extra',
    'q5-theta22-00100', 'q7-theta26-00100', 'q9-theta30-00100',
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    first, later, calibration, h5, f6 = (
        json.loads(path.read_text()) for path in (FIRST, LATER, CALIBRATION, H5, F6))
    assert all(x['passed'] for x in (first, later, calibration, h5, f6))
    entries = {e['name']: e for e in first['entries'] + later['entries']}
    assert set(SOURCES) <= set(entries)
    forward, inverse = local_matrices(FWD), local_matrices(UNIT_OPTIONS)
    fhat = fhat_charge_six_edges()
    active = [(i, row) for i, row in enumerate(fhat) if row]
    assert len(active) == 240
    preimages = right_preimages()
    images = {}
    stats = []
    paths = [FIRST, LATER, CALIBRATION, FWD, UNIT_OPTIONS, H5, F6,
             fock.PBW, *PATHS.values()]
    for name in SOURCES:
        entry = entries[name]
        formal_path = ROOT / entry['formal_payload']
        assert sha(formal_path) == entry['formal_payload_sha256']
        formal = read(formal_path, b'P06F14I1')
        radical = entry.get('first_radical_degree', entry.get('radical_degree'))
        full, groups1 = split_to_unit(formal, forward)
        split = {mask: value for mask, value in full.items()
                 if (mask & 65535).bit_count() == radical}
        del full
        assert split
        split_path = P06 / f'actual-image-curvature-fourform-grade12-h9-post-h5-{name}-split.bin'
        write(split_path, b'P06F14O1', split)
        unit, groups2 = split_to_unit(split, inverse)
        unit_path = P06 / f'actual-image-curvature-fourform-grade12-h9-post-h5-{name}-unit.bin'
        write(unit_path, b'P06F14O1', unit)
        image, hits = target_map(unit, active, preimages)
        target_path = P06 / f'actual-image-curvature-fourform-grade12-h9-post-h5-{name}-target.bin'
        write_target(target_path, image)
        scale = 2 * (1 << (entry['formal_degree'] // 2))
        for row in calibration['rows']:
            cell = row['input'], row['output']
            assert image.get(cell, 0) == scale * row['source_values'][name]
        images[name] = image
        stats.append({'name': name, 'formal_degree': entry['formal_degree'],
                      'radical_degree': radical, 'normalization': scale,
                      'formal_support': len(formal), 'split_support': len(split),
                      'unit_support': len(unit), 'formal_pair_groups': groups1,
                      'split_pair_groups': groups2,
                      'source_actions_reaching_charge_six': hits,
                      'nonzero_target_cells': len(image),
                      'split_payload': str(split_path.relative_to(ROOT)),
                      'split_sha256': sha(split_path),
                      'unit_payload': str(unit_path.relative_to(ROOT)),
                      'unit_sha256': sha(unit_path),
                      'target_payload': str(target_path.relative_to(ROOT)),
                      'target_sha256': sha(target_path)})
        paths.extend((formal_path, split_path, unit_path, target_path))
        print(name, len(formal), len(split), len(unit), len(image), flush=True)
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    witness = (1636, 1641)
    for branch in ('plus', 'minus'):
        names, full_basis = residual_basis(data, branch)
        assert len(full_basis) == 5
        basis = full_basis[:4]
        coordinates = [[vector[names.index(name)] for vector in basis]
                       for name in SOURCES]
        assert rank(coordinates) == 4
        maps = []
        for vector in basis:
            accumulator = defaultdict(int)
            for entry in stats:
                coefficient = vector[names.index(entry['name'])] * (1024 // entry['normalization'])
                for cell, value in images[entry['name']].items():
                    accumulator[cell] += coefficient * value
            maps.append({cell: value for cell, value in accumulator.items() if value})
        assert not maps[0] and not maps[2]
        assert len(maps[1]) == len(maps[3]) == 3036
        pivot = [mapping.get(witness, 0) for mapping in maps]
        assert pivot[1] and pivot[3]
        assert set(maps[1]) == set(maps[3])
        assert all(maps[1][cell] * pivot[3] == maps[3][cell] * pivot[1]
                   for cell in maps[1])
        expected = ([0, -934574206589337600, 0, 103841578509926400]
                    if branch == 'plus' else
                    [0, -2803722619768012800, 0, 2803722619768012800])
        assert pivot == expected
        branches[branch] = {
            'post_h5_source_dimension': 4,
            'h9_candidate_source_coordinate_rank': 4,
            'h9_global_raw_target_rank': 1,
            'h9_global_raw_target_kernel_dimension': 3,
            'normalization_common_denominator': 1024,
            'witness_cell': list(witness),
            'witness_row_scaled_by_1024': [str(value) for value in pivot],
            'nonzero_target_cells_per_basis': [len(mapping) for mapping in maps],
        }
    report = {
        'schema': 'p06-grade12-h9-post-h5-global-target-rank-v1',
        'passed': True,
        'branches': branches,
        'source_stats': stats,
        'literal_fock_input_states_exhausted': 65536,
        'charge_six_fhat_nonzero_edges': 720,
        'target_union_cells_before_source_projection': len(set().union(*(set(m) for m in images.values()))),
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': ('Exact all-input raw Fhat·T·right-Q height-nine target rank one '
                  'on the post-h5 necessary four-plane in both sign branches. '
                  'Every formal source is transported through the exact local-pair '
                  'exterior rotor and calibrated against two saved dual rows. '
                  'Complete ambient h8 correction and the selector remain open; '
                  'no source-dimension reduction or off-shell inference.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
