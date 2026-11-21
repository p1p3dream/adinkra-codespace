#!/usr/bin/env python3
"""Bind the two-column vector gamma constraint graviton gate."""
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

prior_path = ROOT / 'results/low_order_constraints_and_bosonic_cubic_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('vector_gamma_constraint_graviton_gate_v2',):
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
for name in ('adynkra-11d-vector-gamma-constraint-contract-20260913.md', 'adynkra-11d-vector-gamma-constraint-graviton-gate-20260913.md', 'adynkra-11d-vector-gamma-traceless-constraint-proof-20260913.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
result = value['stages'][2]['result']
if result['bad'] or result['gather_bad'] or not result['column_independence_witnesses']:
    raise ValueError('Incomplete column gate')
rank = result['rank']
if rank not in (0, 1, 2):
    raise ValueError('Invalid rank')
if rank == 2 and not result['minor']:
    raise ValueError('Missing nonzero minor')
value = {
    'passed': True,
    'schema': 'vector-gamma-constraint-graviton-gate-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 4,
    'published_domain_multiplicity_premise': 2,
    'independent_highest_columns': 2,
    'leading_graviton_rank': rank,
    'leading_graviton_kernel_dimension': 2-rank,
    'full_scatter_gather_equality_verified': True,
    'zero_momentum_undressed_graviton_excluded_in_this_constraint': rank == 2,
    'global_momentum_continuation_verified': False,
    'gamma_traceless_target_zero_momentum_kernel_dimension_analytic': 43,
    'gamma_traceless_target_nonzero_momentum_kernel_zero_analytic': True,
    'all_vector_parent_constraints_excluded': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/vector_gamma_constraint_graviton_gate_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('VECTOR_GAMMA_CONSTRAINT_GATE_SEALED', bind(output), 'artifacts', len(value['artifacts']))
