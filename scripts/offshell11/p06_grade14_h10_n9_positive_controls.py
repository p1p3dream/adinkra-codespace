#!/usr/bin/env python3
"""Direct unrestricted N9 controls on two conditional h10 selector rows."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n9_radial_wedge_audit import direct

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
W9 = P06 / 'actual-image-selector-n9-radial-wedge-audit.json'
OUT = P06 / 'actual-image-selector-grade14-h10-n9-positive-controls.json'
CASES = (
    ((2452, 1641, 2454, -1), 0, 52, (0, 1, 2, 3, 4, 11, 12, 13, 14), 165),
    ((27031, 5739, 10647, 1), 128, 160, (0, 1, 2, 3, 4, 11, 12, 14, 15), -1320),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(W9.read_text())['passed']
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    entries = []
    for row, left, right, word, expected in CASES:
        inverse = inverse_api.inverse_phys(row[0], rotor)
        total = [Fraction(0), Fraction(0)]
        direct_checks = 0
        contributions = 0
        for (active, radial), coefficient in inverse.items():
            y = join[right].get(active ^ 255)
            if y is None:
                continue
            charge_sign = -1 if (active & 0xaa).bit_count() & 1 else 1
            graded = -1 if active.bit_count() & 1 else 1
            outputs = direct(word, radial)
            assert outputs == dict(wedge(word, radial))
            direct_checks += 1
            for radical_out, step in outputs.items():
                for left_active, z in join[left].items():
                    basis = physical.physical_basis(left_active, radical_out, rotor)
                    frow = 660*(basis.get(row[1], 0) + row[3]*basis.get(row[2], 0))
                    if not frow:
                        continue
                    factor = coefficient*charge_sign*graded*step*frow
                    total[0] += factor*(y[0]*z[0]-y[1]*z[1])
                    total[1] += factor*(y[0]*z[1]+y[1]*z[0])
                    contributions += 1
        assert total == [expected, 0] and direct_checks and contributions
        entries.append({'input': row[0], 'output': row[1], 'fhat_partner': row[2],
                        'left_physical': left, 'right_physical': right,
                        'radical_word': list(word), 'exact_row': [str(value) for value in total],
                        'direct_9_factorial_wedge_checks': direct_checks,
                        'direct_contributions': contributions})
        print(row[0], total, flush=True)
    receipt = {'schema': 'p06-grade14-h10-n9-positive-controls-v1', 'passed': True,
               'entries': entries,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (W9, Path(split.__file__))},
               'scope': 'Direct unrestricted physical-tensor N9 controls on two h10 rows. These tensors are not asserted type768, C_sigma-admissible or O-integral; controls rule out a globally zero row implementation.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
