#!/usr/bin/env python3
"""Bind the complete five-gravitino Noether invariant-space identity."""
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

prior_path = ROOT / 'results/five_fermion_noether_inventory_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('five_fermion_noether_pilot_v1','five_fermion_noether_pilot_v2','five_fermion_noether_pilot_v3','five_fermion_invariant_basis_v2','five_fermion_invariant_basis_v3','five_fermion_invariant_basis_v4','five_fermion_invariant_minor_v1'):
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
for name in ('docs/adynkra-11d-five-fermion-noether-pilot-contract-20260913.md','docs/adynkra-11d-five-fermion-noether-global-proof-20260913.md'):
    bind(ROOT/name)
for p in sorted((ROOT/'results/five_fermion_invariant_basis_v1').iterdir()):
    if p.is_file():bind(p)
bind(ROOT/'cuda/five_fermion_invariant_basis_v1.cu')
bind(ROOT/'scripts/run_five_fermion_invariant_basis_v1.py')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/five_fermion_invariant_minor_v1/device.json').read_text())
expected={'passed':True,'bad':0,'minor_dimension':214,'prime':65521,'sample_join_checks':12288,'sample_join_residuals':0,'actual_residual_rows':2048,'two_sided_inverse_checks':91592,'inverse_residuals':0,'changed_minor_residuals':212,'nonzero_minor_entries':13375,'global_identity_requires_written_covariance_argument':True,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected complete inverse/sample join')
r=json.loads((ROOT/'results/five_fermion_invariant_basis_v4/device.json').read_text())
if not r['full_214_dimensional_basis_found'] or r['modular_rank']!=214 or r['graphs']!=5580 or r['samples']!=2048:raise ValueError('Incomplete basis')
r=json.loads((ROOT/'results/five_fermion_noether_pilot_v3/device.json').read_text())
if not r['pilot_identity_holds'] or r['residuals'] or r['pilot_rows']!=2048 or r['changed_coefficient_controls']!=1116:raise ValueError('Actual residual failed')
if 'Barrier error detected' not in (ROOT/'results/five_fermion_invariant_basis_v1/synccheck.log').read_text():raise ValueError('Missing failed history')
value={'passed':True,'schema':'complete-five-gravitino-noether-v1','receipt_kind':'Artifact binding for exact GPU witnesses plus invariant-space and Grassmann-variation proof, not an automated formal proof checker','new_gpu_validation_stages':28,'scalar_invariant_dimension':214,'complete_evaluation_basis_verified':True,'complete_algebraic_five_gravitino_Noether_identity_verified':True,'all_raw_fermion_components_materialized':False,'failed_basis_v1_retained':True,'off_shell_algebra_closure_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/five_fermion_invariant_minor_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('COMPLETE_FIVE_GRAVITINO_NOETHER_SEALED', bind(output), 'artifacts', len(value['artifacts']))
