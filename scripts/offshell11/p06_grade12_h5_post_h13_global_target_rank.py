#!/usr/bin/env python3
"""Full charge-six Fhat·T·right-Q map at h5 on the grade12 residual five-plane."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade12_h15_source_jet_compression import ROOT, P06, PATHS, residual_basis
from p06_grade14_h8_q1_dual_target_probe import read, write

MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade12-h5-seven-source-dual-target-preflight.json'
PROJECTOR = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector.json'
SOURCE_OPTIONS = P06 / 'actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin'
UNIT_OPTIONS = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_filtered_rotor_d18'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-global-target-rank.json'
SOURCES = (
    ('q3-theta18-20100-copy1', 5),
    ('q5-theta22-20100-copy1', 3),
    ('q7-theta26-20100-copy1', 1),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(source: Path, options: Path, output: Path, radical: int) -> str:
    command = [str(EXE), str(source), str(options), str(output), str(radical)]
    return subprocess.run(command, capture_output=True, text=True, check=True).stdout.strip()


def fhat_charge_six_edges() -> list[list[tuple[int, int]]]:
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    result: list[list[tuple[int, int]]] = [[] for _ in range(65536)]
    for i, middle in enumerate(states):
        for j in range(sizes[i]):
            output_index = starts[i] + j
            output = states[output_index]
            if abs(fock.charge(output)) != 6:
                continue
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if output_index == i else 0)
            if factor:
                result[middle].append((output, factor))
    assert sum(bool(row) for row in result) == 240
    assert sum(map(len, result)) == 720
    return result


def right_preimages() -> list[list[tuple[int, int]]]:
    result: list[list[tuple[int, int]]] = [[] for _ in range(65536)]
    for source in range(65536):
        for target, coefficient in right_q.right_charge_input(source).items():
            result[target].append((source, coefficient))
    assert sum(map(len, result)) == 65536
    return result


def global_target(source: dict[int, int], fhat: list[list[tuple[int, int]]],
                  preimages: list[list[tuple[int, int]]]) -> tuple[dict[tuple[int, int], int], int]:
    result: dict[tuple[int, int], int] = defaultdict(int)
    source_hits = 0
    for ann, cre, parity, scale in fock.terms(source.items()):
        free = 65535 & ~(ann | cre)
        subset = free
        while True:
            state = ann | subset
            middle = state ^ (ann | cre)
            if fhat[middle]:
                coefficient = -scale if (state & parity).bit_count() & 1 else scale
                for original, right_coefficient in preimages[state]:
                    for output, left_coefficient in fhat[middle]:
                        result[(original, output)] += (
                            coefficient * right_coefficient * left_coefficient)
                source_hits += 1
            if subset == 0:
                break
            subset = (subset - 1) & free
    return {cell: value for cell, value in result.items() if value}, source_hits


def write_sparse(path: Path, cells: dict[tuple[int, int], int]) -> None:
    path.write_bytes(b'P06H5TG1' + struct.pack('<I', len(cells)) +
                     b''.join(struct.pack('<HHq', source, output, value)
                              for (source, output), value in sorted(cells.items())))


def main() -> None:
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    manifest = json.loads(MANIFEST.read_text())
    target = json.loads(TARGET.read_text())
    projector = json.loads(PROJECTOR.read_text())
    assert all(x['passed'] for x in data.values())
    assert manifest['passed'] and target['passed'] and projector['passed']
    assert projector['exact_rank_from_quadratic_identity_and_trace'] == 120
    entries = {entry['name']: entry for entry in manifest['entries']}
    fhat = fhat_charge_six_edges()
    preimages = right_preimages()
    images = {}
    source_stats = []
    paths = [*PATHS.values(), MANIFEST, TARGET, PROJECTOR, SOURCE_OPTIONS,
             UNIT_OPTIONS, EXE, fock.PBW]
    for name, radical in SOURCES:
        entry = entries[name]
        formal = ROOT / entry['formal_payload']
        assert sha(formal) == entry['formal_payload_sha256']
        paths.append(formal)
        split_path = P06 / f'actual-image-curvature-fourform-grade12-h5-residual-{name}-split.bin'
        unit_input = P06 / f'actual-image-curvature-fourform-grade12-h5-residual-{name}-split-input.bin'
        unit_path = P06 / f'actual-image-curvature-fourform-grade12-h5-residual-{name}-unit.bin'
        image_path = P06 / f'actual-image-curvature-fourform-grade12-h5-residual-{name}-target.bin'
        split_log = run(formal, SOURCE_OPTIONS, split_path, radical)
        split = read(split_path, b'P06F14O1')
        assert split
        write(unit_input, b'P06F14I1', split)
        unit_log = run(unit_input, UNIT_OPTIONS, unit_path, -1)
        unit = read(unit_path, b'P06F14O1')
        assert unit
        image, hits = global_target(unit, fhat, preimages)
        write_sparse(image_path, image)
        degree = entry['formal_degree']
        normalization = 2 * (1 << (degree // 2))
        for row in target['rows']:
            cell = (row['input'], row['output'])
            assert image.get(cell, 0) == (
                normalization * row['source_values'].get(name, 0))
        images[name] = image
        paths.extend((split_path, unit_input, unit_path, image_path))
        source_stats.append({
            'name': name, 'formal_degree': degree, 'radical_degree': radical,
            'normalization': normalization,
            'split_run': split_log, 'unit_run': unit_log,
            'split_terms': len(split), 'unit_terms': len(unit),
            'unit_source_actions_reaching_charge_six': hits,
            'nonzero_target_cells': len(image),
            'target_payload': str(image_path.relative_to(ROOT)),
            'target_sha256': sha(image_path),
        })
    branches = {}
    for branch in ('plus', 'minus'):
        source_names, basis = residual_basis(data, branch)
        rows = [[vector[source_names.index(name)] for vector in basis]
                for name, _ in SOURCES]
        assert all(row[:4] == [0] * 4 for row in rows)
        coefficient = [row[4] for row in rows]
        assert coefficient == [1049280, -39173120, 3525580800]
        scales = [stat['normalization'] for stat in source_stats]
        target_scale = 4
        assert all((target_scale * value) % scale == 0
                   for value, scale in zip(coefficient, scales))
        scaled = [target_scale * value // scale
                  for value, scale in zip(coefficient, scales)]
        assert scaled == [16395, -2448320, 881395200]
        residual = defaultdict(int)
        for (name, _), multiplier in zip(SOURCES, scaled):
            for cell, value in images[name].items():
                residual[cell] += multiplier * value
        residual = {cell: value for cell, value in residual.items() if value}
        assert len(residual) == 10484
        assert residual[(4, 1641)] == -387193385779200
        assert all(abs(fock.charge(output)) == 6 for _, output in residual)
        branches[branch] = {
            'post_h13_source_dimension': 5,
            'h5_source_coordinate_rank': 1,
            'h5_global_raw_target_rank': 1,
            'h5_global_raw_target_kernel_dimension': 4,
            'residual_basis_vector_index': 4,
            'source_coordinate_coefficients': coefficient,
            'integer_target_combination': scaled,
            'combination_equals': f'{target_scale} times normalized h5 target',
            'union_charge_six_target_cells': len(set().union(*(set(image) for image in images.values()))),
            'nonzero_residual_target_cells': len(residual),
            'exact_nonzero_witness': {'input': 4, 'output': 1641,
                                      'value': str(residual[(4, 1641)])},
        }
    assert branches['plus'] == branches['minus']
    report = {
        'schema': 'p06-grade12-h5-post-h13-global-target-rank-v1',
        'passed': True,
        'source_stats': source_stats,
        'branches': branches,
        'charge_six_fhat_nonzero_edges': 720,
        'literal_fock_input_states_exhausted': 65536,
        'exact_target_calibration_rows': len(target['rows']),
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': 'Exact full raw Fhat·T·right-Q target rank one at height5 on the post-h13 necessary five-plane, for all literal Fock inputs and charge-six outputs. Source, rotor, right-Q, Fhat and normalization are exact; no occupancy-weight sampling. This is target-only. Complete ambient h4 correction may cancel the nonzero target, so no selector reduction or off-shell inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
