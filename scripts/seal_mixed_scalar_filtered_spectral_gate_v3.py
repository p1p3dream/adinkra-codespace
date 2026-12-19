#!/usr/bin/env python3
"""Bind the corrected filtered spectrum, including failed and diagnostic history."""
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

prior_path = ROOT / 'results/mixed_primitive_scalar_extreme_gate_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('mixed_scalar_filtered_spectral_gate_v2', 'mixed_scalar_filtered_spectral_gate_v3'):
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
for path in sorted((ROOT/'results/mixed_scalar_filtered_spectral_gate_v1').iterdir()):
    if path.is_file(): bind(path)
for name in ('cuda/mixed_scalar_filtered_spectral_gate_v1.cu', 'scripts/run_mixed_scalar_filtered_spectral_gate_v1.py', 'docs/adynkra-11d-mixed-scalar-filtered-spectral-contract-20260913.md', 'docs/adynkra-11d-filtered-scalar-degree26-obstruction-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/mixed_scalar_filtered_spectral_gate_v3/device.json').read_text())
expected={'passed':True,'bad':0,'matrix_checks':3140062,'odd_q_row_residuals':0,'odd_q_column_residuals':0,'anticommutator_residuals':0,'extreme_residuals':0,'active_square_checks':23804,'active_square_residuals':0,'broken_matrix_square_residuals':3,'q6_actual_square':435600,'q8_actual_square':15681600,'filtered_minimal_module_rank':241,'filtered_minimal_module_nullity':65295,'rank_121_candidate_verified':False,'regular_graviton_lift_verified':False,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected corrected spectrum')
failed=json.loads((ROOT/'results/mixed_scalar_filtered_spectral_gate_v1/memcheck.json').read_text())
if failed['passed'] or failed['active_square_residuals']!=240: raise ValueError('Missing failed history')
value={'passed':True,'schema':'filtered-scalar-degree26-obstruction-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':8,'failed_v1_retained':True,'diagnostic_v2_not_a_rank121_certificate':True,'degree26_family_excluded_for_all_undressed_graviton_data':True,'all_formal_momentum_repairs_covered':True,'coefficient_field':'C','all_mixed_invariant_operators_excluded':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/mixed_scalar_filtered_spectral_gate_v3/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FILTERED_SCALAR_DEGREE26_OBSTRUCTION_SEALED', bind(output), 'artifacts', len(value['artifacts']))
