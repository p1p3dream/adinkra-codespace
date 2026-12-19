#!/usr/bin/env python3
"""Independent selected q1 h9 row audit using block-factorized exterior minors."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRIMARY = P06 / 'actual-image-curvature-fourform-grade12-h9-q1-dual-target-preflight.json'
SOURCES = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
CPP = ROOT / 'scripts/offshell11/p06_grade12_h9_block_rotor_independent.cpp'
EXE = ROOT / 'results/p06_grade12_h9_block_rotor_independent'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-q1-target-independent-audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from('<Iq', blob, 12 + 12 * i) for i in range(count))


def write(path: Path, records: dict[int, int]) -> None:
    path.write_bytes(b'P06F14I1' + struct.pack('<I', len(records)) +
                     b''.join(struct.pack('<Iq', key, value)
                              for key, value in sorted(records.items())))


def masks(source: int, target: int, degree: int):
    diff = source ^ target
    changed = diff.bit_count()
    if changed > degree or (degree - changed) % 2:
        return
    required = 0
    unchanged = []
    for mode in range(16):
        if diff & (1 << mode):
            required |= 1 << (mode if source & (1 << mode) else 31 - mode)
        else:
            unchanged.append(mode)
    for selected in itertools.combinations(unchanged, (degree - changed) // 2):
        word = required
        for mode in selected:
            word |= (1 << mode) | (1 << (31 - mode))
        yield word


def main() -> None:
    primary, source_manifest = [json.loads(path.read_text()) for path in (PRIMARY, SOURCES)]
    assert primary['passed'] and len(primary['rows']) == 2
    subprocess.run(['c++', '-O3', '-std=c++17', str(CPP), '-o', str(EXE)], check=True)
    source_entries = [e for e in source_manifest['entries'] if e['momentum_degree'] == 1]
    assert len(source_entries) == 2
    formal = {}
    for entry in source_entries:
        cuda = ROOT / entry['cuda_payload']
        positive = reconstruct(read(cuda, b'P06PSGH1'), 14, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        rebuilt = formal_from_theta(positive, 14)
        assert rebuilt == read(ROOT / entry['formal_payload'], b'P06F14I1')
        formal[entry['name']] = rebuilt
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    rows = []
    for item in primary['rows']:
        inp, out = item['input'], item['output']
        reverse = []
        for i, state in enumerate(states):
            for j in range(sizes[i]):
                index = starts[i] + j
                if states[index] != out:
                    continue
                raw = matrix[offsets[i] + j]
                assert raw % 256 == 0
                value = raw // 256 + (660 if index == i else 0)
                if value:
                    reverse.append((state, value))
        assert sorted(reverse) == [tuple(x) for x in item['fhat_reverse_row']]
        functional = defaultdict(int)
        for state, right in right_q.right_charge_input(inp).items():
            for middle, left in reverse:
                for word in masks(state, middle, 18):
                    action = fock.source_action(state, fock.terms([(word, 1)]))
                    functional[word] += right * left * action.get(middle, 0)
        functional = {key: value for key, value in functional.items() if value}
        assert len(functional) == item['unit_functional_support']
        prefix = ROOT / f'results/p06_grade12_h9_block_{inp}'
        input_path = Path(str(prefix) + '_input.bin')
        first_path = Path(str(prefix) + '_n9.bin')
        second_input = Path(str(prefix) + '_second_input.bin')
        output_path = Path(str(prefix) + '_formal.bin')
        write(input_path, functional)
        assert read(input_path, b'P06F14I1') == read(
            P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-input.bin', b'P06F14I1')
        subprocess.run([str(EXE), str(input_path), str(FORWARD), str(first_path), '9'], check=True)
        first = read(first_path, b'P06F14O1')
        assert first == read(P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-n9.bin', b'P06F14O1')
        write(second_input, first)
        subprocess.run([str(EXE), str(second_input), str(INVERSE), str(output_path), '-1'], check=True)
        dual = read(output_path, b'P06F14O1')
        assert dual == read(P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-formal.bin', b'P06F14O1')
        values = {}
        for name, source in formal.items():
            numerator = sum(coeff * dual.get(mask, 0) for mask, coeff in source.items())
            assert numerator % 1024 == 0
            values[name] = numerator // 1024
        assert values == item['source_values']
        rows.append({'input': inp, 'output': out,
                     'unit_functional_support': len(functional),
                     'first_dual_support': len(first),
                     'formal_dual_support': len(dual),
                     'source_values': values})
    x, y = [row['source_values'] for row in rows]
    names = [entry['name'] for entry in source_entries]
    determinant = x[names[0]] * y[names[1]] - x[names[1]] * y[names[0]]
    assert determinant == -768191189068283904000
    report = {
        'schema': 'p06-grade12-h9-q1-target-independent-audit-v1',
        'passed': True,
        'primary_sha256': sha(PRIMARY),
        'source_manifest_sha256': sha(SOURCES),
        'independent_block_rotor_source_sha256': sha(CPP),
        'rows': rows,
        'determinant': determinant,
        'scope': 'Exact two-row q1 target replay: unit right-Q and PBW reverse Fhat, 16-block exterior-minor rotor independently reimplemented at both stages, full dual dictionaries and formal source reconstructions matched. Other h9 sources and ambient h8 correction remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
