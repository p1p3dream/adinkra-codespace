#!/usr/bin/env python3
"""Bind the leading boson-input coaction homotopy inventory."""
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

prior_path = ROOT / 'results/published_leading_recursion_index_audit_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('published_leading_recursion_index_audit_v2',):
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
bind(ROOT/'docs/adynkra-11d-published-leading-recursion-index-contract-20260913.md')
bind(ROOT/'docs/adynkra-11d-published-leading-recursion-index-proof-20260913.md')
bind(ROOT/'docs/adynkra-11d-published-leading-fermion-recursion-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/published_leading_recursion_index_audit_v2/device.json').read_text())
expected={'passed':True,'bad':0,'index_checks':56320,'index_residuals':0,'polynomial_checks':226875,'recursion_residuals':0,'intermediate_residuals':0,'wrong_index_controls':1760,'wrong_metric_controls':1100,'coefficient_mutation_detected':1,'fermion_checks':465850,'fermion_residuals':0,'fermion_intermediate_residuals':0,'wrong_fermion_index_controls':1980,'leading_bosonic_recursion_shorthand_join_verified':True,'full_source_phase_join_verified':False,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected recursion index audit')
value={'passed':True,'schema':'published-leading-recursion-index-audit-v2','leading_fermion_recursion_reduction_verified':True,'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':4,'leading_bosonic_recursion_shorthand_join_verified':True,'physical_field_phase_dictionary_verified':False,'higher_threeform_normalization_resolved':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/published_leading_recursion_index_audit_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('PUBLISHED_LEADING_RECURSION_INDEX_AUDIT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
