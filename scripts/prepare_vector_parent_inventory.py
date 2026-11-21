#!/usr/bin/env python3
"""Serialize the existing scalar inventory without representation arithmetic."""
import hashlib
import json
from pathlib import Path
import re
import struct

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_inventory_v1'
out.mkdir(exist_ok=True)
destination = out / 'input.bin'
if destination.exists():
    raise ValueError('Refusing to overwrite inventory input')
source = root / 'src/eleven_dimensional_prepotential.rs'
report = root / 'results/adynkra_11d_prepotential_inventory_validation.json'
text = source.read_text()
(out / 'scalar_inventory_source.rs').write_bytes(source.read_bytes())
section = text.split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0]
fixtures = re.findall(r'"([0-9* ]+)"', section)
if len(fixtures) != 17:
    raise ValueError('Unexpected scalar fixture layout')
value = json.loads(report.read_text())
if not value['passed'] or value['levels_checked'] != 33:
    raise ValueError('Missing scalar reference')
rows = []
for level in range(33):
    for token in fixtures[min(level, 32-level)].split():
        multiplicity, label = token.split('*') if '*' in token else ('1', token)
        rows.append((level, *(int(c) for c in label), int(multiplicity)))
with destination.open('wb') as stream:
    stream.write(b'VECINV01')
    stream.write(struct.pack('<i', len(rows)))
    for row in rows:
        stream.write(struct.pack('<7i', *row))
    for level in value['level_checks']:
        stream.write(struct.pack('<Q', level['expected_exterior_power_dimension']))
metadata = {'rows': len(rows), 'coefficient_arithmetic_performed': False,
            'inputs': [{'path': str(p.relative_to(root)), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                       for p in (source, report, destination)],
            'scope': 'Scalar, vector and spinor tensor inventory preflight. No SUSY maps, gauge structure or existence proof.'}
(out / 'input_manifest.json').write_text(json.dumps(metadata, indent=2) + '\n')
print(json.dumps({'serialized_rows': len(rows)}))
