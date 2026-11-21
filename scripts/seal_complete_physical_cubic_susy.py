#!/usr/bin/env python3
"""Bind all four complete physical cubic supersymmetry sectors."""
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

prior_path = ROOT / 'results/primitive_scalar_obstruction_and_h_h_susy_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('threepoint_three_fermion_susy_ward_v1',):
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
 'adynkra-11d-three-fermion-cubic-susy-contract-20260913.md',
 'adynkra-11d-three-fermion-cubic-susy-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
ward=json.loads((ROOT/'results/threepoint_three_fermion_susy_ward_v1/device.json').read_text())
if ward['ward_residuals'] or ward['inner_mismatches'] or ward['outer_mismatches'] or ward['complex_rows']!=67108864 or ward['inner_independent_checks']!=11354112 or ward['outer_independent_checks']!=201326592:
    raise ValueError('Incomplete three-fermion witness')
value = {
    'passed': True,
    'schema': 'complete-physical-cubic-susy-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'declared_on_shell_constant_parameter_cubic_sectors':{
        'A_A_psi':28901376,
        'h_A_psi':15138816,
        'h_h_psi':7929856,
        'psi_psi_psi':67108864,
    },
    'total_declared_complex_Ward_rows':119078912,
    'all_declared_on_shell_cubic_sectors_verified':True,
    'three_fermion_independent_contraction_checks':212680704,
    'off_shell_Noether_identity_verified':False,
    'nonlinear_supersymmetry_transformations_constructed':False,
    'quartic_completion_verified':False,
    'full_BV_master_action_verified':False,
    'new_gravitational_dynamics_discovered':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output = ROOT / 'results/complete_physical_cubic_susy_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('COMPLETE_PHYSICAL_CUBIC_SUSY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
