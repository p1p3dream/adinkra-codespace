#!/usr/bin/env python3
"""Bind the complete leading coaction basis and exact normalization witness."""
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

prior_path = ROOT / 'results/leading_susy_coaction_inventory_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('leading_susy_closed_space_basis_v2','leading_susy_coaction_solve_v1'):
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
bind(ROOT/'docs/adynkra-11d-leading-susy-coaction-global-proof-20260913.md')
bind(ROOT/'scripts/decode_leading_susy_coaction_witness_v1.py')
bind(ROOT/'results/leading_susy_coaction_solve_v1/rational_witness.json')
bind(Path(__file__).resolve())
for name in ('cuda/leading_susy_closed_space_basis_v1.cu','scripts/run_leading_susy_closed_space_basis_v1.py'):
    bind(ROOT/name)
failed=ROOT/'results/leading_susy_closed_space_basis_v1'
for name in ('probe','memcheck.json','memcheck.json.bin','memcheck.log','run.log','progress.json'):
    bind(failed/name)
f=json.loads((failed/'memcheck.json').read_text())
if f['passed'] or f['gauge_image_rank']!=77 or f['closed_space_rank']!=81:raise ValueError('Failed history mismatch')
r=json.loads((ROOT/'results/leading_susy_closed_space_basis_v2/device.json').read_text())
expected={'passed':True,'bad':0,'graph_count':2031,'gauge_image_rank':78,'closed_space_rank':82,'sample_count':2048,'minor_determinant_mod_65521':33934,'minor_residuals':0,'minor_inverse_checks':13448,'unspanned_sample_tail_entries':0}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected basis')
r=json.loads((ROOT/'results/leading_susy_coaction_solve_v1/device.json').read_text())
expected={'passed':True,'bad':0,'rank':82,'augmented_rank':82,'reconstruction_failures':0,'exact_row_checks':2214,'exact_row_residuals':0,'numerator_bound_bits':401,'certificate_prime_count':27,'extra_checks':4096,'extra_residuals':0,'derivative_checks':4096,'derivative_residuals':0,'matrix_mutation_detected':1,'unexpected_physical_coefficients':0,'leading_component_normalization_verified':True,'full_published_source_comparison_verified':False,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected coaction solve')
w=json.loads((ROOT/'results/leading_susy_coaction_solve_v1/rational_witness.json').read_text())
if w['physical_coefficients']!=[[15,1],[0,1],[60,1],[0,1]]:raise ValueError('Unexpected physical coefficients')
value={'passed':True,'schema':'leading-susy-coaction-global-comparison-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':8,'failed_basis_attempt_retained':True,'closed_quotient_basis_verified':True,'leading_fermion_to_boson_coaction_verified':True,'global_rational_gauge_witness_mod_ideal_constructed':True,'explicit_ideal_generator_coefficients_exported':False,'momentum_dependent_coaction_verified':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/leading_susy_coaction_solve_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LEADING_COACTION_GLOBAL_COMPARISON_SEALED', bind(output), 'artifacts', len(value['artifacts']))
