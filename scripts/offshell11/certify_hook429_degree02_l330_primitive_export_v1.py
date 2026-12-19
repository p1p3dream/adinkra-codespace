#!/usr/bin/env python3
"""Export the 672-term primitive 84-paired null L330 input to Fhat."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_degree02_form_head_l330_null_v1.json'
OUT = BASE / 'hook429_degree02_l330_primitive_export_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    assert source['passed']
    content = source['full_active_active_L330_integer_content']
    raw = source['full_active_active_L330_output_for_minus_two_scaled_source']
    assert len(raw) == 672 and content == 50243567616
    primitive = [[a, b, physical, real // content, imag // content]
                 for a, b, physical, real, imag in raw]
    assert all(44 <= physical < 128 and
               (real, imag) in ((1, 0), (-1, 0), (0, 1), (0, -1))
               for a, b, physical, real, imag in primitive)
    assert len({(a, b) for a, b, _, _, _ in primitive}) == 120
    report = {
        'schema': 'hook429_degree02_l330_primitive_export_v1',
        'passed': True,
        'source_normalization': 'full L330 null active-active output of -2 times the normalized old four-form combination 22*col7-42*col13-7*col14-11*col16, divided by integer content 50243567616',
        'radical_degree': 2, 'physical_factor': '84',
        'support': len(primitive), 'radical_pairs': 120,
        'records': primitive,
        'boundary': 'Primitive raw L330 null-symbol input for a future intrinsic Fhat computation. It is not an Fhat image, source-condition result or physical-head witness.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support': len(primitive)}))


if __name__ == '__main__':
    main()
