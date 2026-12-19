#!/usr/bin/env python3
"""Bind the complete constructive leading target-tensor basis."""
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

prior_path = ROOT / 'results/leading_gauge_tensor_basis_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('leading_source_target_tensor_basis_v2',):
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
 'adynkra-11d-leading-target-tensor-basis-contract-20260913.md',
 'adynkra-11d-leading-target-tensor-basis-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/leading_source_target_tensor_basis_v2/device.json').read_text())
expected={'bad':0,'graph_count':2031,'sample_count':1024,'symmetry_checks':540672,'ambient_rank':45,'ideal_rank':19,'minor_determinant_mod_65521':40935,'minor_residuals':0,'minor_inverse_checks':4050,'unspanned_sample_tail_entries':0,'quotient_basis_dimension':26}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected or incomplete gauge tensor basis')
for name in ('cuda/leading_source_target_tensor_basis.cu','scripts/run_leading_source_target_tensor_basis.py','results/leading_source_target_tensor_basis_v1/probe','results/leading_source_target_tensor_basis_v1/memcheck.json','results/leading_source_target_tensor_basis_v1/memcheck.json.bin','results/leading_source_target_tensor_basis_v1/memcheck.log','results/leading_source_target_tensor_basis_v1/run.log'):
    bind(ROOT/name)
value={
    'passed':True,
    'schema':'leading-target-tensor-basis-v2',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'complete_ambient_target_tensor_basis_verified':True,
    'complete_quotient_target_tensor_basis_dimension':26,
    'differential_matrix_constructed':False,
    'global_polynomial_identity_verified':False,
    'full_gravitino_source_representative_expanded':False,
    'published_index_convention_derivation_complete':False,
    'normalized_superfield_comparison_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/leading_source_target_tensor_basis_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LEADING_TARGET_TENSOR_BASIS_SEALED', bind(output), 'artifacts', len(value['artifacts']))
