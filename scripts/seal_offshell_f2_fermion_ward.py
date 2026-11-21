#!/usr/bin/env python3
"""Bind the off-shell algebraic F-squared supersymmetry sector."""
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

prior_path = ROOT / 'results/complete_physical_cubic_susy_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('offshell_f2_fermion_ward_v1',):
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
 'adynkra-11d-offshell-f2-fermion-ward-contract-20260913.md',
 'adynkra-11d-offshell-f2-fermion-ward-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
ward=json.loads((ROOT/'results/offshell_f2_fermion_ward_v1/device.json').read_text())
for key in ('ward_residuals','independent_dot_mismatches','four_form_extraction_mismatches','Pauli_antisymmetry_residuals'):
    if ward[key]:
        raise ValueError('Nonzero residual: '+key)
if ward['off_shell_real_rows']!=1226649600 or ward['independent_dot_checks']!=1226649600 or ward['four_form_extraction_checks']!=14868480 or ward['Pauli_antisymmetry_checks']!=40888320:
    raise ValueError('Incomplete off-shell coefficient coverage')
value = {
    'passed':True,
    'schema':'offshell-f2-fermion-ward-v1',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'off_shell_algebraic_F_squared_rows':1226649600,
    'independent_integer_dot_checks':1226649600,
    'field_equations_or_physical_polarization_conditions_used':False,
    'full_offshell_Noether_identity_verified':False,
    'off_shell_supersymmetry_algebra_closure_verified':False,
    'nonlinear_completion_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output = ROOT/'results/offshell_f2_fermion_ward_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('OFFSHELL_F2_FERMION_WARD_SEALED', bind(output), 'artifacts', len(value['artifacts']))
