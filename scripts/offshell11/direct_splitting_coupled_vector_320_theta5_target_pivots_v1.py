#!/usr/bin/env python3
"""Complete 88-coordinate physical pivot frame for the theta5 W320 target."""

import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair_sector
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE / 'coupled_vector_320_theta5_target_highest_v1.json'
W = BASE / 'theta9_w320_dual_pairing.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT = BASE / 'coupled_vector_320_theta5_target_pivots_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    w = json.loads(W.read_text())
    assert highest['passed'] and w['passed']
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g, c, _ = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    rows = []
    pivots = []
    for k in range(6):
        for label in ('16', '128'):
            basis = highest['modules'][str(k)][label]['basis']
            owners = defaultdict(list)
            for copy, seed in enumerate(basis):
                for radical, active, coefficient in seed:
                    owners[tuple(radical), tuple(active)].append((copy, coefficient))
            covectors = w['highest_covectors'][label]['covector_rows']
            assert len(covectors) == (4 if label == '16' else 2)
            for copy in range(len(basis)):
                choices = [(abs(items[0][1]), key, items[0][1])
                           for key, items in owners.items()
                           if len(items) == 1 and items[0][0] == copy]
                assert choices, (k, label, copy)
                _, (radical, active), coefficient = min(choices)
                mask, physical_phase = pair_sector.mapped_mask(radical, active, spinor)
                assert mask.bit_count() == 5 and (mask & 65535).bit_count() == k
                pivot = {'radical_degree': k, 'target_type': label,
                         'exterior_copy': copy, 'physical_mask': mask,
                         'abstract_coefficient': coefficient,
                         'physical_phase': list(physical_phase)}
                pivots.append(pivot)
                for spin_copy, covector in enumerate(covectors):
                    rows.append({'radical_degree': k, 'target_type': label,
                                 'exterior_copy': copy, 'W320_copy': spin_copy,
                                 'physical_mask': mask,
                                 'covector': covector})
    assert len(rows) == 88
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta5-target-pivots-v1',
        'passed': True,
        'invariant_target_coordinate_rows': len(rows),
        'exterior_unique_pivots': pivots,
        'paired_physical_rows': rows,
        'injection_proof': ('Within each radical grade and target type, '
                            'every exterior highest copy has a coordinate '
                            'absent from all other copies. The pinned '
                            'spinor transport sends it to a nonzero '
                            'physical mask, and the archived independent '
                            'W320 highest covectors separate the four '
                            'spinor16 or two vector-spinor128 copies.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (HIGHEST, W, PHASE, Path(__file__))},
        'boundary': ('Complete target coordinate frame, not yet the '
                     '119-column source image or its cokernel functional.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rows': len(rows), 'pivots': len(pivots)}))


if __name__ == '__main__':
    main()
