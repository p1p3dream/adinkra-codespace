#!/usr/bin/env python3
"""Bind the exact homogeneous graviton correction inventory."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
records = {}
cache = {}

def bind(path, expected=None):
    st = path.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if key not in cache:
        with path.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest()
        after = path.stat()
        if key != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
            raise ValueError('Changed during hashing: ' + str(path))
        cache[key] = digest
    digest = cache[key]
    if expected is not None and digest != expected:
        raise ValueError('Input hash mismatch: ' + str(path))
    name = str(path.relative_to(ROOT))
    if name in records and records[name] != digest:
        raise ValueError('Conflicting binding')
    records[name] = digest
    return digest

prior_path = ROOT / 'results/filtered_scalar_degree30_generated_module_rank_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('graviton_homogeneous_repair_inventory_v1',):
    folder = ROOT / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if not value['passed'] or [s['mode'] for s in value['stages']] != ['memcheck', 'synccheck', 'device', 'replay']:
        raise ValueError('Missing validation')
    bind(report)
    for name, digest in value['source_and_binary_hashes'].items():
        bind(ROOT / name, digest)
    for stage in value['stages']:
        for ext, key in (('.json', 'report_sha256'), ('.log', 'log_sha256'), ('.json.bin', 'payload_sha256')):
            bind(folder / (stage['mode'] + ext), stage[key])
bind(ROOT/'docs/adynkra-11d-graviton-homogeneous-repair-inventory-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/graviton_homogeneous_repair_inventory_v1/device.json').read_text())
expected={'passed':True,'bad':0,'independent_exterior_weight_checks':4767633,'source_dimension_and_duality_checks':9350757,'momentum_degrees':list(range(9)),'homogeneous_map_dimensions':[1,0,4,1,5,0,2,0,1],'constraint_kernel_conditions_solved':False,'lower_rank_graviton_lift_constructed':False,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected graviton repair inventory')
bind(ROOT/'docs/adynkra-11d-graviton-homogeneous-repair-inventory-contract-20260913.md')
bind(ROOT/'scripts/decode_graviton_homogeneous_repair_inventory_v1.py')
bind(ROOT/'results/graviton_homogeneous_repair_inventory_v1/compact_channels.json')
value={'passed':True,'schema':'homogeneous-graviton-repair-inventory-v1','receipt_kind':'Artifact binding for exact GPU character inventory and written completeness argument','new_gpu_validation_stages':4,'combined_theta_minus_twice_momentum_degree':16,'homogeneous_map_dimensions':[1,0,4,1,5,0,2,0,1],'correction_parameters_with_fixed_leading_graviton':13,'explicit_intertwiner_basis_constructed':False,'constraint_kernel_conditions_solved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/graviton_homogeneous_repair_inventory_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('HOMOGENEOUS_GRAVITON_REPAIR_INVENTORY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
