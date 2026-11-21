#!/usr/bin/env python3
"""Bind the complete algebraic flux three-gravitino Noether sector."""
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
for family in ('flux_three_fermion_noether_pilot_v1','flux_three_fermion_noether_full_v1','flux_three_fermion_grassmann_audit_v1'):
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
for name in ('docs/adynkra-11d-flux-three-fermion-noether-contract-20260913.md','docs/adynkra-11d-flux-three-fermion-noether-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
for source,header in [('cuda/unrestricted_three_fermion_noether.cu','cuda/unrestricted_three_fermion_noether_shared_v1.cuh'),('cuda/flux_three_fermion_noether_pilot_v1.cu','cuda/flux_three_fermion_noether_shared_v1.cuh')]:
    original=(ROOT/source).read_text();expected_prefix='#pragma once\n'+original[:original.index('int main(int argc')]
    if (ROOT/header).read_text()!=expected_prefix:raise ValueError('Changed frozen producer prefix')
r=json.loads((ROOT/'results/flux_three_fermion_noether_full_v1/device.json').read_text())
expected={'passed':True,'bad':0,'all_oriented_rows':695844864,'distinct_cubic_rows':230630400,'residuals':0,'independent_integer_dot_checks':2783379456,'independent_integer_dot_residuals':0,'factor_packing_checks':39716864,'max_factor':48,'max_accumulation':144,'changed_coefficient_controls':9484032,'full_fixed_flux_coefficient_identity_holds':True,'five_fermion_Noether_verified':False,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected full flux identity')
r=json.loads((ROOT/'results/flux_three_fermion_noether_pilot_v1/device.json').read_text())
if not r['pilot_identity_holds'] or r['residuals'] or r['pilot_rows']!=131072:raise ValueError('Pilot mismatch')
r=json.loads((ROOT/'results/flux_three_fermion_grassmann_audit_v1/device.json').read_text())
if not r['passed'] or r['bad'] or r['independent_four_grassmann_checks']!=2048 or r['changed_coefficient_controls']!=1024:raise ValueError('Grassmann audit mismatch')
value={'passed':True,'schema':'complete-flux-three-gravitino-noether-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':12,'complete_algebraic_flux_three_gravitino_Noether_sector_verified':True,'all_fourforms_by_equivariant_component_coverage':True,'five_fermion_Noether_verified':False,'full_nonlinear_algebra_closure_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/flux_three_fermion_noether_full_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('COMPLETE_FLUX_THREE_GRAVITINO_NOETHER_SEALED', bind(output), 'artifacts', len(value['artifacts']))
