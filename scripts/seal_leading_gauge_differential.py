#!/usr/bin/env python3
"""Bind the complete constructive leading gauge-tensor basis."""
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

prior_path = ROOT / 'results/leading_source_target_tensor_basis_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('leading_gauge_differential_v2',):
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
 'adynkra-11d-leading-gauge-differential-contract-20260913.md',
 'adynkra-11d-leading-gauge-differential-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/leading_gauge_differential_v2/device.json').read_text())
expected={'bad':0,'quotient_rank':14,'quotient_nullity':5,'rank_witness_pivot_product_mod_65521':50171,'ideal_descent_residuals':0,'prediction_checks':22528,'prediction_residuals':0,'kernel_checks':130,'kernel_residuals':0,'mutation_detected':1}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected differential result')
for name in ('cuda/leading_gauge_differential.cu','scripts/run_leading_gauge_differential.py','results/leading_gauge_differential_v1/probe','results/leading_gauge_differential_v1/memcheck.json','results/leading_gauge_differential_v1/memcheck.json.bin','results/leading_gauge_differential_v1/memcheck.log','results/leading_gauge_differential_v1/synccheck.log','results/leading_gauge_differential_v1/run.log'):
    bind(ROOT/name)
value={
    'passed':True,
    'schema':'leading-gauge-differential-v2',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'complete_ambient_gauge_tensor_basis_verified':True,
    'quotient_gauge_differential_rank':14,
    'quotient_gauge_differential_nullity':5,
    'complete_quotient_gauge_tensor_basis_dimension':19,
    'differential_matrix_constructed':True,
    'global_polynomial_identity_verified':False,
    'full_gravitino_source_representative_expanded':False,
    'published_index_convention_derivation_complete':False,
    'normalized_superfield_comparison_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/leading_gauge_differential_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LEADING_GAUGE_DIFFERENTIAL_SEALED', bind(output), 'artifacts', len(value['artifacts']))
