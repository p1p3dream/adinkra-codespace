#!/usr/bin/env python3
"""Bind the exact quartic-fermion gauge-slice coefficient result."""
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

prior_path = ROOT / 'results/supercovariant_bilinears_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('quartic_fermion_gauge_slice_v1',):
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
for note in (
 'adynkra-11d-quartic-fermion-gauge-slice-contract-20260913.md',
 'adynkra-11d-quartic-fermion-gauge-slice-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/quartic_fermion_gauge_slice_v1/device.json').read_text())
for key in ('bad','independent_raw_dot_mismatches','exact_kernel_residuals','exact_particular_residuals','rational_reconstruction_failures'):
    if r[key]:
        raise ValueError('Nonzero gauge-slice residual: '+key)
if r['gauge_slice_rows']!=63258624 or r['independent_raw_dot_checks']!=507510784 or r['exact_solution_kernel_row_checks']!=63258624:
    raise ValueError('Incomplete coverage')
if not r['candidate_space_consistent'] or r['candidate_column_rank']!=3 or r['affine_kernel_dimension']!=0 or r['particular_and_kernel_vectors']!=[{'denominator':2,'numerators':[0,1,1]}]:
    raise ValueError('Unexpected coefficient space')
value={
    'passed':True,
    'schema':'quartic-fermion-gauge-slice-v1',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'declared_gauge_slice_unique_contact_combination_verified':True,
    'contact_coefficients_numerators':[0,1,1],
    'contact_coefficients_denominator':2,
    'unrestricted_three_fermion_Noether_verified':False,
    'full_quartic_Noether_completion_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/quartic_fermion_gauge_slice_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('QUARTIC_GAUGE_SLICE_SEALED', bind(output), 'artifacts', len(value['artifacts']))
