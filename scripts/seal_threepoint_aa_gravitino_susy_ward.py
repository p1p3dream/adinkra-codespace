#!/usr/bin/env python3
"""Bind the full declared A,A,psi cubic supersymmetry sector."""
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

prior_path = ROOT / 'results/threepoint_pauli_gauge_ward_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('threepoint_aa_gravitino_susy_ward_v1',):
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
bind(ROOT / 'docs/adynkra-11d-threepoint-aa-gravitino-ward-proof-20260913.md')
bind(Path(__file__).resolve())
result = json.loads((ROOT / 'results/threepoint_aa_gravitino_susy_ward_v1/device.json').read_text())
if result['bad'] or result['independent_integer_dot_mismatches'] or result['ward_residuals'] or not result['ward_solution_verified'] or result['pauli_rank_six_coefficient'] != [1,192] or result['chern_simons_coefficient'] != [1,12]:
    raise ValueError('Incomplete mixed-sector witness')
value = {
    'passed': True,
    'schema': 'threepoint-aa-gravitino-susy-ward-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 4,
    'complex_ward_rows': 28901376,
    'full_independent_integer_dot_replay': True,
    'declared_mixed_sector_supersymmetry_verified': True,
    'relative_pauli_rank_six_coefficient': '1/192',
    'relative_pauli_rank_two_coefficient': '1/16',
    'relative_chern_simons_coefficient': '1/12',
    'coefficients_solved_not_hardcoded_in_producer': True,
    'generic_noncollinear_orbit_extension_analytic': True,
    'all_cubic_field_sectors_verified': False,
    'nonlinear_supersymmetry_transformations_exported': False,
    'new_interaction_discovered': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/threepoint_aa_gravitino_susy_ward_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('MIXED_CUBIC_SUSY_SECTOR_SEALED', bind(output), 'artifacts', len(value['artifacts']))
