#!/usr/bin/env python3
"""All-cell bridge from normalized grade12 geometric CUDA columns to null jets."""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from p06_grade12_q2_h7_formal_sources import read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade14_h8_q1_dual_target_probe import read as read_formal

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
JETS = P06 / 'actual-image-curvature-fourform-grade12-h7-geometric-first-jets.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json'
OFFROW = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-offrow-normalization-check4.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-geometric-scale-bridge.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    jets = json.loads(JETS.read_text())
    target = json.loads(TARGET.read_text())
    offrow = json.loads(OFFROW.read_text())
    assert jets['passed'] and target['passed'] and offrow['passed']
    assert len(jets['entries']) == 4
    entries = []
    inputs = [JETS, TARGET, OFFROW, OPTIONS, EXE]
    for q, theta, power, radical in ((2, 16, 7, 7), (4, 20, 5, 5),
                                     (6, 24, 3, 3), (8, 28, 1, 1)):
        name = f'q{q}-theta{theta}-00010'
        entry = next(x for x in jets['entries'] if x['name'] == name)
        payload = P06 / f'actual-image-curvature-fourform-grade12-{name}-longitudinal.bin'
        positive = reconstruct(read(payload), theta, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, theta)
        source_path = P06 / f'actual-image-curvature-fourform-grade12-{name}-common-formal-bridge.bin'
        write(source_path, formal)
        rotated_path = P06 / f'actual-image-curvature-fourform-grade12-{name}-common-h7-rotated-bridge-correct.bin'
        subprocess.run([str(EXE), str(source_path), str(OPTIONS),
                        str(rotated_path), str(radical)], check=True, capture_output=True)
        rotated = read_formal(rotated_path, b'P06F14O1')
        split = read_formal(ROOT / entry['split_payload'], b'P06H12J7')
        assert len(rotated) == len(split) == entry['split_support']
        assert set(rotated) == set(split)
        assert all(rotated[mask] == 2 * split[mask] for mask in split)
        assert entry['physical_to_GPU_map_scale'] == -(1 << power)
        inputs.extend((payload, source_path, rotated_path, ROOT / entry['split_payload']))
        entries.append({'name': name, 'power': power, 'source_scale': -(1 << power),
                        'all_cell_support': len(split), 'all_cell_equal': True})
    source = read_formal(P06 / 'actual-image-curvature-fourform-grade12-q2-theta16-00010-common-formal-bridge.bin',
                         b'P06F14I1')
    selected = []
    for inp, out in ((54817, 26898), (27031, 5739),
                     (5737, 5739), (2452, 1641)):
        dual_path = P06 / f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d16-formal.bin'
        dual = read_formal(dual_path, b'P06F14O1')
        numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
        assert numerator % 512 == 0
        direct = numerator // 512
        target_entry = next(x for x in target['rows'] + offrow['rows']
                            if (x['input'], x['output']) == (inp, out))
        assert direct == target_entry['source_values']['q2-theta16-00010']
        selected.append({'input': inp, 'output': out, 'direct_formal_dual': direct,
                         'normalized_split_target': target_entry['source_values']['q2-theta16-00010']})
        inputs.append(dual_path)
    report = {'schema': 'p06-grade12-h7-geometric-scale-bridge-v1', 'passed': True,
              'all_cell_entries': entries, 'four_independent_row_checks': selected,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              'scope': 'All-cell normalized CUDA-to-null geometric source bridge, two selected q2 rows, and two nonzero off-row controls. Other source channels and full h7 selector remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), entries, selected)


if __name__ == '__main__':
    main()
