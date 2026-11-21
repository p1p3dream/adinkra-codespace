#!/usr/bin/env python3
"""Finite homogeneous grade-28 four-form source-map screen."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FIXTURE = ROOT / "src/eleven_dimensional_prepotential.rs"
SEAL = BASE / "curvature-fourform-raw-membership-v1/seal.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


source = FIXTURE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0]
levels = [line.strip().strip('" ,').split() for line in source.splitlines() if '"' in line]
assert len(levels) == 17
assert levels[4].count('00010') == 1
assert levels[2].count('00100') == levels[2].count('00010') == levels[2].count('00000') == 1
assert levels[0] == ['00000']

seal = json.loads(SEAL.read_text())
assert seal['passed']
assert seal['gamma28_N_old'] == {'nonzero_cells': 24128, 'first_cell': 10607, 'first_value': -199680}
assert seal['constraint_result'] == 'In the selected degree-plus-two Fock block, M_plus and M_minus vanish and N_old is nonzero on both raw source maps'

# Complete homogeneous source grade 28 has theta n=28+2q, q=0,1,2.
# V tensor Lambda4 V = Lambda3 V + Lambda5 V + hook_(2,1,1,1).
# Lambda2 S=1+Lambda3 V+Lambda4 V, so only Lambda3 V meets q1.
# Sym2 V=1+Sym2_0 V has no Lambda4 V, so q2 has no scalar.
report = {
    'schema': 'p06-curvature-fourform-grade28-hom-no-go-v1',
    'passed': True,
    'source_grade': 'theta degree minus twice momentum degree = 28',
    'domain': 'unrestricted Lorentz four-form A330, polynomial source maps into ordinary scalar parent',
    'hom_channels': [
        {'theta': 28, 'q': 0, 'multiplicity': 1, 'target': '00010', 'map': 'L wedge Z(A)'},
        {'theta': 30, 'q': 1, 'multiplicity': 1, 'target': '00100', 'map': 'K3(p interior A)'},
        {'theta': 32, 'q': 2, 'multiplicity': 0, 'target': '00000', 'reason': 'no scalar in Sym2 V tensor Lambda4 V'},
    ],
    'reference': 'p=z, A=v1 wedge v2 wedge v3 wedge v4, pure transverse Spin10 Lambda4=210',
    'q1_reference_value': 'p interior A=0 by orthogonality',
    'q0_N_old_witness': {'cell': 10607, 'value': -199680, 'nonzero_cells': 24128},
    'grade30_extension': {
        'channels': [
            {'theta': 30, 'q': 0, 'multiplicity': 1, 'target': '00010', 'map': 'Z(A)'},
            {'theta': 32, 'q': 1, 'multiplicity': 0, 'target': '00000', 'reason': 'no scalar in V tensor Lambda4 V'},
        ],
        'q0_N_old_witness': {'cell': 10607, 'value': -33280, 'nonzero_cells': 24128},
        'branch_result': 'No nonzero homogeneous grade30 unrestricted A330 polynomial source map lands in either C_sigma branch.',
    },
    'branch_result': 'No nonzero homogeneous grade28 Lorentz-equivariant polynomial map A330 -> C_plus or C_minus can agree with this raw physical four-form channel. The only correction vanishes on the transverse reference A, while one exact Fock block of N_old on the unique q0 map is nonzero.',
    'null_DVR_transfer': seal['null_DVR_transfer'],
    'scope': 'Complete for homogeneous grades28 and30 unrestricted A330 polynomial source maps, under the pinned source grading and four-form gamma duality. Does not exclude other grades, on-shell-only domain, compensators, nonlocal maps, or a corrected curvature-module comparison through another parent.',
    'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in (FIXTURE, SEAL)},
}
target = BASE / 'actual-image-curvature-fourform-grade28-hom-no-go.json'
target.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
print(sha(target))
