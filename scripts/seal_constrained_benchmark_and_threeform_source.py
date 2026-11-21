#!/usr/bin/env python3
"""Bind the analytic finite source map and minimal cyclic comparison."""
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

prior_path = ROOT / 'results/finite_minimal_cyclic_source_comparison_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or not prior['minimal_cohomological_source_pairing_identified']:
    raise ValueError('Prior comparison missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('fourd_chiral_resolution_benchmark_v1', 'component_threeform_source_representative_v1', 'fourd_old_minimal_polynomial_probe_v1', 'fourd_old_minimal_action_polynomial_v1'):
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
for name in ('adynkra-4d-chiral-constrained-resolution-20260913.md', 'adynkra-11d-threeform-source-representative-20260913.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'constrained-benchmark-and-threeform-source-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proofs, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'recovered_old_minimal_gpu_validation_stages': 8,
    'all_momentum_chiral_conjugation_verified': True,
    'all_rank_chiral_pregauge_exactness_proved_analytically': True,
    'finite_rank_homotopy_benchmark_range': [0, 64],
    'old_minimal_global_hessian_momentum_degree': 4,
    'old_minimal_coordinate_join_newly_verified': False,
    'constant_threeform_source_representative_identified': True,
    'ordered_threeform_leading_source': '-sum(a<b<c) (lambda C Gamma^a theta)(lambda C Gamma^b theta)(lambda C Gamma^c theta) A_abc',
    'threeform_descent_coefficient_checks': 6075168,
    'higher_momentum_threeform_representative_expanded': False,
    'source_cubic_interaction_reproduced': False,
    'naive_first_order_11D_scalar_chirality_class_excluded': True,
    'first_order_scope': 'Nonzero constant-coefficient Lorentz-covariant constraint linear in a single spinor derivative on one scalar U; only constant solutions',
    'higher_order_scalar_constraints_excluded': False,
    'eleven_dimensional_constrained_reduction_constructed': False,
    'irreducibility_proved': False,
    'main_84_suite_index_modified': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/constrained_benchmark_and_threeform_source_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('CONSTRAINED_AND_THREEFORM_SEALED', bind(output), 'artifacts', len(value['artifacts']))
