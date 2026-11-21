#!/usr/bin/env python3
"""Serialize existing genome block metadata without coefficient arithmetic."""
import hashlib
import json
from pathlib import Path
import struct

root = Path(__file__).resolve().parent.parent
out = root / 'results/fourd_adynkrafield_polynomial_join_v1'
out.mkdir(exist_ok=True)
source = root / 'results/adynkra_4d_n1_adynkrafield_operator_validation.json'
value = json.loads(source.read_text())
blocks = value['supergravity_genome_blocks']
assert len(blocks) == 16 and value['passed']
payload = b'AFBLOCK1' + struct.pack('<i', len(blocks))
for b in blocks:
    payload += struct.pack('<7i', b['left_degree'], b['right_degree'],
                           b['irrep']['left'], b['irrep']['right'],
                           b['coordinate_offset'], b['dimension'],
                           b['factorial_denominator'])
with (out / 'blocks.bin').open('xb') as stream:
    stream.write(payload)
paths = [source, root / 'data/adynkra_4d_n1_genomes.json',
         root / 'src/adynkrafield_operator.rs',
         root / 'src/adynkra_derivative_intertwiners.rs']
manifest = {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths}
(out / 'input_manifest.json').write_text(json.dumps({
    'source_hashes': manifest,
    'blocks_sha256': hashlib.sha256(payload).hexdigest(),
    'host_work': 'Existing block metadata parsing and serialization only.',
}, indent=2) + '\n')
