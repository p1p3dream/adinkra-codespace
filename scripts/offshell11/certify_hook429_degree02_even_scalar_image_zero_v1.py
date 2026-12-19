#!/usr/bin/env python3
"""Bind the focused degree-two scalar line to the exact odd-image parity theorem."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
PRIMITIVE = BASE / 'hook429_degree02_l330_primitive_export_v1.json'
SCALAR_AUDIT = BASE / 'hook429_degree02_l330_84_scalar_audit_v1.json'
FRAME_BRIDGE = BASE / 'hook429_degree02_l330_strict_scalar_bridge_v1.json'
IMAGE = ROOT / 'results/constrained_construction_scalar14_image_generator_v1/normal.json'
SIGN = ROOT / 'docs/constrained-construction-scalar14-primitive-sign-result-20260913.md'
PARITY = ROOT / 'docs/constrained-construction-scalar14-sl2-compression-audit-20260913.md'
GENERATOR = ROOT / 'docs/constrained-construction-scalar14-image-generator-frozen-gate-20260913.md'
OUT = BASE / 'hook429_degree02_even_scalar_image_zero_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primitive = json.loads(PRIMITIVE.read_text())
    scalar = json.loads(SCALAR_AUDIT.read_text())
    bridge = json.loads(FRAME_BRIDGE.read_text())
    image = json.loads(IMAGE.read_text())
    assert all(row['passed'] for row in (primitive, scalar, bridge, image))
    assert len(primitive['records']) == primitive['support'] == 672
    assert primitive['radical_degree'] == 2
    assert primitive['physical_factor'] == '84'
    assert all(a < b and 44 <= physical < 128 and
               (real, imaginary) in ((1, 0), (-1, 0), (0, 1), (0, -1))
               for a, b, physical, real, imaginary in primitive['records'])
    assert bridge['exact_ratio_to_archived_scalar_K1_N2_tensor'] == [-1, 0]
    assert image['valuation'] == 3 and image['characteristic_zero']
    assert [row['degree'] for row in image['degree_projections']] == [
        3, 5, 7, 9, 11, 13]
    assert all(any(row['v_num']) and any(row['u_num'])
               for row in image['degree_projections'])
    sign = SIGN.read_text()
    parity = PARITY.read_text()
    generator = GENERATOR.read_text()
    assert 'odd-parity combination' in sign
    assert 'AP=PA' in parity and 'Pq=-qP' in parity
    assert 'relevant odd N block has simple degrees3,5,7,9,11,13' in generator
    report = {
        'schema': 'hook429_degree02_even_scalar_image_zero_v1',
        'passed': True,
        'input_scalar_radical_degree': 2,
        'input_spin9_scalar_cells': 672,
        'exact_image_operator_scalar_rank': 1,
        'image_covector_radical_degree_support': [3, 5, 7, 9, 11, 13],
        'pure_degree_two_scalar_fhat_image_identically_zero': True,
        'proof': 'The physical 84 times radical two-form tensor is an exact Spin9 scalar and agrees with the archived scalar K1,N2 line. Its integral PBW radical degree is two, so P=(-1)^N is +1. The sealed primitive sign makes the scalar Fhat image P-odd. Since q squared and the eight-radical-factor A commute with P, Fhat commutes with P at unit momentum; the exact graded scaling extends that zero to the split near-null polynomial chart. An even input cannot map to the odd rank-one image.',
        'boundary': 'Zero for the pure active-active radical-degree-two scalar L330 component only. Other L330 components, especially mixed active-radical odd-degree terms, and higher source corrections are not evaluated. This is not a zero theorem for the full focused parent, a C_sigma result, or an irreducibility claim.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMITIVE, SCALAR_AUDIT, FRAME_BRIDGE, IMAGE,
                          SIGN, PARITY, GENERATOR, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'pure_n2_image': 0}))


if __name__ == '__main__':
    main()
