#!/usr/bin/env python3
"""Bind the three exact degree-30 graviton ray repairs."""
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

prior_path = ROOT / 'results/mixed_scalar_filtered_spectral_gate_v3/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('filtered_scalar_degree30_graviton_ray_lift_v1',):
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
for name in ('docs/adynkra-11d-filtered-scalar-degree30-ray-lift-contract-20260913.md','docs/adynkra-11d-filtered-scalar-degree30-ray-lift-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/filtered_scalar_degree30_graviton_ray_lift_v1/device.json').read_text())
expected={'passed':True,'bad':0,'top_matrix_checks':65536,'top_matrix_residuals':0,'inactive_matrix_checks':3139618,'inactive_matrix_residuals':0,'all_six_ray_repairs_verified':True,'global_graviton_lift_verified':False,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected ray gate')
for i,stage in enumerate(r['stages']):
    if stage!={'descendant':5*i,'checks':131072,'repair':[18923520,-18923520] if i==2 else [0,0],'raw_residuals':[4,4] if i==2 else [0,0],'residuals':[0,0],'changed_repair_residuals':[4,4]}:raise ValueError('Unexpected ray stage')
value={'passed':True,'schema':'filtered-scalar-degree30-graviton-ray-lift-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':4,'three_descendants_both_ray_lifts_verified':True,'global_graviton_lift_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/filtered_scalar_degree30_graviton_ray_lift_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FILTERED_SCALAR_DEGREE30_RAY_LIFT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
