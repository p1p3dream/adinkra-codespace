#!/usr/bin/env python3
"""Bind the bounded quadratic scalar-constraint result."""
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

prior_path = ROOT / 'results/constrained_benchmark_and_threeform_source_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or not prior['constant_threeform_source_representative_identified']:
    raise ValueError('Prior comparison missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_quadratic_constraint_lie_closure_v1',):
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
bind(ROOT / 'docs/adynkra-11d-quadratic-scalar-constraint-proof-20260913.md')
premise_path = ROOT / 'results/scalar_quadratic_constraint_preflight_v1/published_inventory_premise.json'
premise = json.loads(premise_path.read_text())
if premise['antisymmetric_spinor_channels'] != [1, 165, 330]:
    raise ValueError('Unexpected inventory')
bind(premise_path)
bind(ROOT / premise['path'], premise['sha256'])
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'quadratic-scalar-constraint-comparison-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 4,
    'class': 'Single scalar U, constant Lorentz-equivariant homogeneous quadratic spinor derivative constraints, no gauge quotient or compensators',
    'nonempty_channel_subsets': 7,
    'channel_lie_dimensions': [1, 496, 496],
    'subsets_with_zero_nonnull_fiber': 6,
    'surviving_scalar_constraint_nonnull_fiber_dimension': 843448320,
    'scalar_fiber_dimension_method': 'Analytic Clifford Fock argument, not an expanded GPU spectrum replay',
    'published_channel_completeness_premise': True,
    'characteristic_on_shell_solutions_excluded': False,
    'higher_order_scalar_constraints_excluded': False,
    'irreducibility_proved': False,
    'main_84_suite_index_modified': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/quadratic_scalar_constraint_comparison_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('QUADRATIC_SCALAR_CONSTRAINT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
