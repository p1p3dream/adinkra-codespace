#!/usr/bin/env python3
"""Bind the scalar quartic primitive-graviton obstruction."""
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

prior_path = ROOT / 'results/quadratic_scalar_constraint_comparison_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or prior['subsets_with_zero_nonnull_fiber'] != 6:
    raise ValueError('Prior comparison missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_quartic_graviton_weight_probe_v1', 'scalar_quartic_primitive_graviton_gate_v1'):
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
for name in ('adynkra-11d-scalar-quartic-inventory-preflight-20260913.md', 'adynkra-11d-scalar-quartic-graviton-lift-obstruction-20260913.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'scalar-quartic-graviton-lift-obstruction-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proofs, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'graviton_highest_vector_dimension': 353120,
    'graviton_highest_vector_nonzero': 293816,
    'highest_raising_equations': 1064136,
    'highest_raising_nonzero': 0,
    'canonical_spinor_charge_clifford_join_verified': True,
    'primitive_contraction_coefficients': 283888,
    'primitive_contraction_nonzero': 0,
    'quartic_primitive_residual_nonzero': 176040,
    'nonzero_chirality_bins': [-12, -8, -4, 0, 4, 8, 12],
    'scope': 'Polynomial or formal momentum lifts through p=0 containing the undressed independent degree16 graviton65 of one scalar U, with no gauge quotient or compensators',
    'pure_scalar_quartic_fails_undressed_graviton_lift': True,
    'every_nonzero_scalar_p_squared_shift_also_fails': True,
    'scalar_q_p_squared_subalgebra_necessary_spinor_order': 14,
    'order14_sufficiency_proved': False,
    'derivative_dressed_embeddings_excluded': False,
    'characteristic_on_shell_solutions_excluded': False,
    'unrestricted_scalar_reductions_excluded': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/scalar_quartic_graviton_lift_obstruction_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('SCALAR_QUARTIC_GRAVITON_LIFT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
