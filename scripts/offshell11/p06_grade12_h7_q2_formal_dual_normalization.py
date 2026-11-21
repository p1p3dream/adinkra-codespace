#!/usr/bin/env python3
"""Exact q2 nongeometric CUDA-column normalization for selected h7 dual rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_q2_h7_formal_sources import read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade14_h8_q1_dual_target_probe import read as read_formal

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
SOURCES = P06 / 'actual-image-curvature-fourform-grade12-q2-h7-formal-sources.json'
COPIES = P06 / 'actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json'
HOOK = P06 / 'actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json'
SELECTED = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json'
OFFROW = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-offrow-normalization-check4.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-q2-formal-dual-normalization.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    sources = json.loads(SOURCES.read_text())
    copies = json.loads(COPIES.read_text())
    hook = json.loads(HOOK.read_text())
    targets = [json.loads(path.read_text()) for path in (SELECTED, OFFROW)]
    assert sources['passed'] and all(x['passed'] for x in targets)
    source_entries = []
    inputs = [SOURCES, COPIES, HOOK, SELECTED, OFFROW]
    for entry in sources['entries']:
        name = entry['name']
        payload = ROOT / (next(x for x in copies['entries'] if x['copy'] == 1)['payload']
                          if name.endswith('00010-extra') else hook['payload'])
        positive = reconstruct(read(payload), 16, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, 16)
        saved = read_formal(ROOT / entry['formal_payload'], b'P06F14I1')
        assert formal == saved
        assert len(formal) == entry['formal_support']
        values = []
        for inp, out in ((54817, 26898), (27031, 5739),
                         (5737, 5739), (2452, 1641)):
            dual_path = P06 / f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d16-formal.bin'
            dual = read_formal(dual_path, b'P06F14O1')
            numerator = sum(value * dual.get(mask, 0) for mask, value in formal.items())
            assert numerator % 512 == 0
            observed = numerator // 512
            target = next(row for receipt in targets for row in receipt['rows']
                          if (row['input'], row['output']) == (inp, out))
            assert observed == target['source_values'][name]
            values.append({'input': inp, 'output': out, 'row_value': observed})
            inputs.append(dual_path)
        inputs.extend((payload, ROOT / entry['formal_payload']))
        source_entries.append({'name': name, 'formal_support': len(formal),
                               'all_cell_source_reconstruction_equal': True,
                               'selected_and_offrow_values': values})
    report = {'schema': 'p06-grade12-h7-q2-formal-dual-normalization-v1',
              'passed': True, 'entries': source_entries,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              'scope': 'Both nongeometric q2 sources independently reconstructed from their own normalized CUDA columns, not subjected to the geometric -2^L rule. Four direct formal-dual selected/off-row contracts each. No h7 selector inference.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), [(x['name'], [v['row_value'] for v in x['selected_and_offrow_values']])
                     for x in source_entries])


if __name__ == '__main__':
    main()
