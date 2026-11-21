#!/usr/bin/env python3
"""Bind the exact five-gravitino invariant-space inventory."""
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

prior_path = ROOT / 'results/flux_three_fermion_noether_full_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('five_fermion_noether_inventory_v1',):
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
bind(ROOT/'docs/adynkra-11d-five-fermion-noether-inventory-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/five_fermion_noether_inventory_v1/device.json').read_text())
expected={'passed':True,'bad':0,'independent_reverse_order_checks':1537701,'weight_duality_checks':1537701,'exterior_dimensions':[1,352,61776,7207200,628828200,43766442720],'raw_parameter_five_fermion_components':1400526167040,'scalar_invariant_dimension':214,'five_fermion_Noether_verified':False,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected five-fermion inventory')
value={'passed':True,'schema':'five-gravitino-noether-invariant-inventory-v1','receipt_kind':'Artifact binding for exact GPU character inventory and written argument','new_gpu_validation_stages':4,'scalar_invariant_dimension':214,'explicit_invariant_basis_constructed':False,'five_fermion_Noether_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/five_fermion_noether_inventory_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FIVE_GRAVITINO_NOETHER_INVENTORY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
