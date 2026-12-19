#!/usr/bin/env python3
"""Reject the archived-intertwiner p-null probe as a physical head readout."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
PROBE = BASE / 'hook429_k3_pnull_raw_scalar_probe_v1.json'
QN = ROOT / 'results/constrained_construction_scalar14_qn_v1/normal.json.bin'
JOIN = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
OUT = BASE / 'hook429_k3_pnull_probe_frame_rejection_v1.json'
TARGETS = ((137, 44, 128), (136, 44, 129),
           (136, 45, 128), (129, 127, 128))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    probe = json.loads(PROBE.read_text())
    assert probe['passed']
    qn = QN.read_bytes()
    assert qn[:8] == b'SC14QN01'
    sizes = [85184, 310464, 592704, 720896, 1376256, 1376256]
    offset = 7032 + 4 * sum(sizes[:4])
    p4 = memoryview(qn)[offset:offset + 4 * sizes[4]].cast('i')
    p5 = memoryview(qn)[offset + 4 * sizes[4]:
                         offset + 4 * (sizes[4] + sizes[5])].cast('i')
    blob = JOIN.read_bytes()
    assert blob[:8] == b'FK256J01'
    i18_offset = 8 + 168 + 1024 * 16 + 2 * 65536 * 16 + 65536 * 4
    i18 = memoryview(blob)[i18_offset:i18_offset + 65536 * 4].cast('i')
    rows = []
    for active, physical84, right in TARGETS:
        b, c = physical84 - 44, right - 128
        basis = []
        for mode in (p4, p5):
            numerator = sum(i18[active * 256 + 128 + j] *
                            mode[(b * 128 + j) * 128 + c]
                            for j in range(128))
            basis.append(Fraction(numerator, 18))
        rows.append(basis)
    assert rows == [[Fraction(-2, 9), Fraction(14, 3)],
                    [Fraction(2, 9), Fraction(-14, 3)],
                    [Fraction(2, 9), Fraction(-14, 3)],
                    [Fraction(-2, 9), Fraction(14, 3)]]
    observed = probe['four_selected_physical_scalar_coordinates']
    assert observed == [[0, 3567255552]] * 4
    # Every 84 x 128 x 128 invariant scalar has opposite values in rows 0 and 1.
    assert all(row[0] == -rows[0][0] and row[1] == -rows[0][1]
               for row in rows[1:3])
    assert observed[0] != [-z for z in observed[1]]
    report = {
        'schema': 'hook429_k3_pnull_probe_frame_rejection_v1',
        'passed': True,
        'scalar14_basis10_11_selected_rows': [
            [[z.numerator, z.denominator] for z in row] for row in rows],
        'archived_probe_selected_rows': observed,
        'archived_probe_in_physical_scalar_span': False,
        'previous_pnull_probe_is_not_a_physical_head_readout': True,
        'proof': 'The two complete Spin9-invariant 84 x 128 x 128 scalar tensors in the saved scalar14 physical basis have opposite signs at selected targets 0 and 1. Every linear combination therefore does too. The archived-intertwiner p-null probe has equal nonzero values at those targets. Its source/physical-frame adapter cannot be used as the old hook-parent head readout. This is an exact two-row contradiction, not an inference from a small approximate fit.',
        'boundary': 'The rejection invalidates the previous p-null physical-head interpretation, not the exact abstract source intertwiner bridge. It does not decide whether the correctly transported old source has nonzero raw L330 or Fhat image.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (PROBE, QN, JOIN, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'rejected': True}))


if __name__ == '__main__':
    main()
