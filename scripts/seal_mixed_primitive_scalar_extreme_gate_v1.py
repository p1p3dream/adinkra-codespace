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

prior_path = ROOT / 'results/published_leading_recursion_index_audit_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('mixed_primitive_scalar_extreme_gate_v1',):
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
bind(ROOT/'docs/adynkra-11d-mixed-primitive-scalar-degree16-contract-20260913.md')
bind(ROOT/'docs/adynkra-11d-mixed-primitive-scalar-degree16-obstruction-proof-20260913.md')
bind(ROOT/'scripts/decode_mixed_primitive_scalar_extreme_gate_v1.py')
bind(ROOT/'results/mixed_primitive_scalar_extreme_gate_v1/compact_witness.json')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/mixed_primitive_scalar_extreme_gate_v1/device.json').read_text())
expected={'passed':True,'bad':0,'matrix_checks':3140062,'odd_q_row_residuals':0,'odd_q_column_residuals':0,'anticommutator_residuals':0,'extreme_residuals':0,'extreme_entries':[3960,3960],'extreme_square':15681600,'odd_root_polynomial_at_zero':11025,'odd_root_polynomial_at_eight':2027025,'forced_qzero_square_numerator':78400,'forced_qzero_square_denominator':169,'rational_integrality_obstruction':True,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected mixed extreme gate')
value={'passed':True,'schema':'mixed-primitive-scalar-degree16-obstruction-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':4,'declared_six_dimensional_mixed_family_excluded_for_all_undressed_graviton_data':True,'all_formal_momentum_repairs_covered':True,'coefficient_field':'C','all_mixed_invariant_operators_excluded':False,'gauge_subquotients_excluded':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/mixed_primitive_scalar_extreme_gate_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('MIXED_PRIMITIVE_SCALAR_DEGREE16_OBSTRUCTION_SEALED', bind(output), 'artifacts', len(value['artifacts']))
