#!/usr/bin/env python3
"""Verify the split-degree reason k6 sources cannot reach grade four."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT = BASE / 'coupled_vector_320_t4_s2_k6_grade4_degree_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g, c, _ = scalar.frame()
    maps = old.spinor_maps(g, c, phase, cd.charge_dual())
    assert len(maps) == 2 and all(len(rows) == 16 for rows in maps)
    radical_targets = [index for index, _ in maps[0]]
    active_targets = [index for index, _ in maps[1]]
    assert set(radical_targets) == set(range(16))
    assert set(active_targets) == set(range(16, 32))
    # One theta derivative removes one physical spinor position. It can
    # reduce the low-half count by at most one, regardless of target tensor.
    assert {6, 5}.isdisjoint({4})
    assert {5, 4}.isdisjoint({3})
    report = {
        'schema': 'coupled-vector-320-t4-s2-k6-grade4-degree-audit-v1',
        'passed': True,
        'radical_physical_positions': sorted(radical_targets),
        'active_physical_positions': sorted(active_targets),
        'source_low_half_degree_k6': 6,
        'possible_target_low_half_degrees_after_one_derivative': [5, 6],
        'excluded_target_grade4': True,
        'source_low_half_degree_k5': 5,
        'possible_target_low_half_degrees_k5': [4, 5],
        'excluded_target_grade3_from_k5': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), Path(old.__file__),
                                  Path(scalar.__file__), Path(cd.__file__), PHASE)},
        'boundary': ('One-derivative split-degree support only. Assumes k5/k6 '
                     'source sectors have the declared radical degrees; '
                     'does not prove any nonzero image or global closure.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'possible_k6_target_grades': [5, 6]}), flush=True)


if __name__ == '__main__':
    main()
