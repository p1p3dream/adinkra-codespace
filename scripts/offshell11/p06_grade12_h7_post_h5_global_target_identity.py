#!/usr/bin/env python3
"""Exact all-input h7 raw target on the post-h5 grade12 four-plane."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
import tempfile
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read, write
from p06_grade12_h5_post_h13_global_target_rank import (
    ROOT, P06, PATHS, residual_basis, fhat_charge_six_edges, right_preimages,
    UNIT_OPTIONS, EXE,
)

MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'
Q2_AUDIT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-pair-factorized-audit.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json'
F6 = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json'
CALIBRATION = [P06 / f'actual-image-curvature-fourform-grade12-h7-post-h5-row{inp}-target.json'
               for inp in (2452, 5737, 8596)]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h5-global-target-identity.json'
GEOM = ('q2-theta16-00010', 'q4-theta20-00010',
        'q6-theta24-00010', 'q8-theta28-00010')
Q2_COMBO = 'q2-basis2-combined'
Q2_COEFFS = {'q2-theta16-00010': -573510017,
             'q2-theta16-00010-extra': -8695908,
             'q2-theta16-10100': 1534572}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def local_matrices(path: Path) -> list[tuple[int, int, int, int]]:
    data = struct.unpack('<128i', path.read_bytes())
    result = []
    for i in range(16):
        lo, hi = data[4*i:4*i+4], data[4*(16+i):4*(17+i)]
        assert (lo[0], lo[2], hi[0], hi[2]) == (i, 16+i, i, 16+i)
        a, b, c, d = lo[1], lo[3], hi[1], hi[3]
        assert a*d-b*c == 2
        result.append((a, b, c, d))
    return result


def split_to_unit(source: dict[int, int], matrices: list[tuple[int, int, int, int]]) -> tuple[dict[int, int], int]:
    groups: dict[tuple[int, int], dict[int, int]] = defaultdict(dict)
    for mask, coefficient in source.items():
        low, high = mask & 65535, mask >> 16
        occupied, doubled = low | high, low & high
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((high >> i) & 1) << j for j, i in enumerate(singles))
        parity = sum(((high >> i) & 1) * ((low >> (i+1)).bit_count())
                     for i in range(16)) & 1
        key = (occupied, doubled)
        groups[key][packed] = groups[key].get(packed, 0) + (-coefficient if parity else coefficient)
    output = {}
    for (occupied, doubled), entries in groups.items():
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vector = [entries.get(k, 0) for k in range(1 << len(singles))]
        for j, i in enumerate(singles):
            bit = 1 << j
            a, b, c, d = matrices[i]
            for base in range(len(vector)):
                if base & bit:
                    continue
                low, high = vector[base], vector[base | bit]
                vector[base] = a*low + c*high
                vector[base | bit] = b*low + d*high
        factor = 1 << doubled.bit_count()
        for packed, value in enumerate(vector):
            value *= factor
            if not value:
                continue
            active = radical = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            parity = sum(((active >> i) & 1) * ((radical >> (i+1)).bit_count())
                         for i in range(16)) & 1
            mask = radical | (active << 16)
            assert mask not in output
            output[mask] = -value if parity else value
    return output, len(groups)


def target_map(source: dict[int, int], active_fhat: list[tuple[int, list[tuple[int, int]]]],
               preimages: list[list[tuple[int, int]]]) -> tuple[dict[tuple[int, int], int], int]:
    output: dict[tuple[int, int], int] = defaultdict(int)
    hits = 0
    for ann, cre, parity, scale in fock.terms(source.items()):
        for middle, left_edges in active_fhat:
            if middle & cre != cre or middle & ann:
                continue
            state = middle ^ (ann | cre)
            factor = -scale if (state & parity).bit_count() & 1 else scale
            for original, right_factor in preimages[state]:
                for destination, left_factor in left_edges:
                    output[(original, destination)] += factor * right_factor * left_factor
            hits += 1
    return {cell: value for cell, value in output.items() if value}, hits


def write_target(path: Path, cells: dict[tuple[int, int], int]) -> None:
    payload = bytearray(b'P06H7TG1' + struct.pack('<I', len(cells)))
    for (source, output), value in sorted(cells.items()):
        payload += struct.pack('<HH', source, output)
        payload += value.to_bytes(16, 'little', signed=True)
    path.write_bytes(payload)


def rank(rows: list[list[int]]) -> int:
    matrix = [[Fraction(x) for x in row] for row in rows]
    pivot = 0
    for column in range(4):
        index = next((i for i in range(pivot, len(matrix)) if matrix[i][column]), None)
        if index is None:
            continue
        matrix[pivot], matrix[index] = matrix[index], matrix[pivot]
        factor = matrix[pivot][column]
        matrix[pivot] = [x / factor for x in matrix[pivot]]
        for i in range(len(matrix)):
            if i != pivot and matrix[i][column]:
                factor = matrix[i][column]
                matrix[i] = [x-factor*y for x, y in zip(matrix[i], matrix[pivot])]
        pivot += 1
    return pivot


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    q2_audit = json.loads(Q2_AUDIT.read_text())
    assert manifest['passed'] and q2_audit['passed']
    assert json.loads(H5.read_text())['passed'] and json.loads(F6.read_text())['passed']
    entries = {e['name']: e for e in manifest['entries']}
    assert len(entries) == 12
    q2_split = ROOT / q2_audit['actual_split_payload']
    assert sha(q2_split) == q2_audit['actual_split_payload_sha256']
    matrices = local_matrices(UNIT_OPTIONS)
    fhat = fhat_charge_six_edges()
    active_fhat = [(i, row) for i, row in enumerate(fhat) if row]
    assert len(active_fhat) == 240
    preimages = right_preimages()
    sources = {Q2_COMBO: read(q2_split, b'P06F14O1')}
    for name in GEOM:
        entry = entries[name]
        source_path = ROOT / entry['payload']
        assert sha(source_path) == entry['payload_sha256']
        sources[name] = read(source_path, entry['payload_magic'].encode())
    maps = {}
    stats = []
    input_paths = [MANIFEST, Q2_AUDIT, H5, F6, q2_split, UNIT_OPTIONS,
                   fock.PBW, *PATHS.values(), *CALIBRATION]
    for name, source in sources.items():
        unit, groups = split_to_unit(source, matrices)
        unit_path = P06 / f'actual-image-curvature-fourform-grade12-h7-post-h5-{name}-unit.bin'
        write(unit_path, b'P06F14O1', unit)
        if name in GEOM:
            with tempfile.TemporaryDirectory(prefix='p06-h7-unit-canary-') as directory:
                input_path = Path(directory) / 'input.bin'
                output_path = Path(directory) / 'output.bin'
                write(input_path, b'P06F14I1', source)
                subprocess.run([str(EXE), str(input_path), str(UNIT_OPTIONS),
                                str(output_path), '-1'], check=True,
                               capture_output=True, text=True)
                assert unit == read(output_path, b'P06F14O1')
        image, hits = target_map(unit, active_fhat, preimages)
        target_path = P06 / f'actual-image-curvature-fourform-grade12-h7-post-h5-{name}-target.bin'
        write_target(target_path, image)
        maps[name] = image
        stats.append({'name': name, 'split_support': len(source),
                      'pair_groups': groups, 'unit_support': len(unit),
                      'source_actions_reaching_charge_six': hits,
                      'nonzero_target_cells': len(image),
                      'unit_payload': str(unit_path.relative_to(ROOT)),
                      'unit_sha256': sha(unit_path),
                      'target_payload': str(target_path.relative_to(ROOT)),
                      'target_sha256': sha(target_path)})
        input_paths.extend((unit_path, target_path))
        if name in GEOM:
            input_paths.append(ROOT / entries[name]['payload'])
        print(name, len(source), len(unit), len(image), flush=True)
    for path in CALIBRATION:
        for row in json.loads(path.read_text())['rows']:
            cell = row['input'], row['output']
            for name in GEOM:
                scale = 1 << (entries[name]['formal_degree'] // 2)
                assert maps[name].get(cell, 0) == scale * row['source_values'][name]
            expected = 256 * sum(c * row['source_values'][name]
                                 for name, c in Q2_COEFFS.items())
            assert maps[Q2_COMBO].get(cell, 0) == expected
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    for branch in ('plus', 'minus'):
        names, basis = residual_basis(data, branch)
        assert len(basis) == 5
        basis = basis[:4]
        six_names = [*GEOM, 'q2-theta16-00010-extra', 'q2-theta16-10100']
        coordinate_rows = [[vector[names.index(name)] for vector in basis]
                           for name in six_names]
        assert rank(coordinate_rows) == 2
        basis_maps = []
        for vector in basis:
            extra = vector[names.index('q2-theta16-00010-extra')]
            hook = vector[names.index('q2-theta16-10100')]
            assert extra % Q2_COEFFS['q2-theta16-00010-extra'] == 0
            multiplier = extra // Q2_COEFFS['q2-theta16-00010-extra']
            assert hook == multiplier * Q2_COEFFS['q2-theta16-10100']
            residual = defaultdict(int)
            for cell, value in maps[Q2_COMBO].items():
                residual[cell] += multiplier * value
            q2_geometry = vector[names.index(GEOM[0])] - multiplier * Q2_COEFFS[GEOM[0]]
            for cell, value in maps[GEOM[0]].items():
                residual[cell] += q2_geometry * value
            for name in GEOM[1:]:
                scale = 256 // (1 << (entries[name]['formal_degree'] // 2))
                coefficient = vector[names.index(name)] * scale
                for cell, value in maps[name].items():
                    residual[cell] += coefficient * value
            residual = {cell: value for cell, value in residual.items() if value}
            basis_maps.append({'q2_combination_multiplier': multiplier,
                               'nonzero_target_cells': len(residual)})
            assert not residual
        branches[branch] = {'post_h5_source_dimension': 4,
                            'h7_candidate_source_coordinate_rank': 2,
                            'h7_global_raw_target_rank': 0,
                            'basis_maps': basis_maps}
    report = {
        'schema': 'p06-grade12-h7-post-h5-global-target-identity-v1',
        'passed': True,
        'branches': branches,
        'source_stats': stats,
        'charge_six_fhat_nonzero_edges': 720,
        'literal_fock_input_states_exhausted': 65536,
        'target_map_union_cells_before_cancellation': len(set().union(*(set(image) for image in maps.values()))),
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(input_paths))},
        'scope': ('Exact all-input raw Fhat·T·right-Q height-seven target identity on the '
                  'post-h5 necessary four-plane in both sign branches. Six active '
                  'source channels have coordinate rank two, but their normalized '
                  'charge-six target maps cancel identically across N7/N5/N3/N1. '
                  'This is target-only, not a constrained correction or selector '
                  'survival claim. Higher heights and full quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
