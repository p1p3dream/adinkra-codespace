#!/usr/bin/env python3
"""Bind the global rational first-momentum metric source comparison."""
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

prior_path = ROOT / 'results/first_momentum_fourform_gauge_differential_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('fourform_recurrence_candidate_global_comparison_v1','threeform_first_momentum_factorization_v1'):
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
bind(ROOT/'docs/adynkra-11d-fourform-global-comparison-contract-20260913.md')
bind(ROOT/'docs/adynkra-11d-fourform-global-comparison-proof-20260913.md')
bind(ROOT/'results/fourform_recurrence_candidate_global_comparison_v1/rational_witness.json')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/fourform_recurrence_candidate_global_comparison_v1/device.json').read_text())
expected={'bad':0,'ranks':[18,18,18],'augmented_ranks':[18,18,18],'pivot_pattern_residuals':0,'rational_reconstruction_failures':0,'exact_row_residuals':0,'exact_row_checks':96,'numerator_bound_bits':34,'certificate_prime_count':3,'extra_sample_residuals':0,'extra_sample_checks':160,'matrix_mutation_detected':1,'global_fourform_recurrence_candidate_comparison_verified':True,'full_published_source_comparison_verified':False}
if any(r[k]!=v for k,v in expected.items()):raise ValueError('Unexpected global comparison')
r=json.loads((ROOT/'results/threeform_first_momentum_factorization_v1/device.json').read_text())
expected={'bad':0,'fb_factorization_checks':20444160,'fb_factorization_residuals':0,'repeated_derivative_checks':5575680,'repeated_derivative_residuals':0,'vector_ghost_threeform_checks':958320,'vector_ghost_threeform_residuals':0,'nonzero_fb_coefficients':464640,'broken_fb_residuals':1,'broken_hb_residuals':1,'first_momentum_threeform_factors_through_field_strength':True}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected potential factorization')
value={'passed':True,'schema':'first-momentum-threeform-recurrence-candidate-global-comparison-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':8,'global_rational_threeform_recurrence_candidate_comparison_verified':True,'global_threeform_gauge_witness_constructed':True,'full_potential_first_jet_covered':True,'hook_representative_identically_zero':True,'unchanged_printed_candidate_verified':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/fourform_recurrence_candidate_global_comparison_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('GLOBAL_THREEFORM_CANDIDATE_COMPARISON_SEALED', bind(output), 'artifacts', len(value['artifacts']))
