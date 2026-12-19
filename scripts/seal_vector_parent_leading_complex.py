#!/usr/bin/env python3
"""Join immutable exact-rank and chain receipts for the bounded leading complex."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAMILIES = {
    'vector_parent_inventory_v1': 1,
    'vector_parent_highest_embedding_v1': 5,
    'vector_parent_y_remaining_copies_v1': 8,
    'vector_parent_y_cartan_wedge_v1': 1,
    'spinor_y_noncartan_highest_v1': 1,
    'vector_parent_x_copies_v1': 4,
    'vector_parent_y_mixed_images_v1': 1,
    'vector_parent_mixed_kernel_v1': 1,
    'vector_parent_redefinition_highest_v1': 6,
    'spinor_redefinition_x_highest_v1': 1,
    'vector_parent_redefinition_y_wedge_v1': 1,
    'vector_parent_redefinition_x_images_v1': 1,
    'vector_parent_redefinition_chain_v1': 1,
}
MODES = {'memcheck', 'synccheck', 'device', 'replay'}
records = {}
cache = {}


def sha(p):
    st = p.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if key not in cache:
        with p.open('rb') as f:
            digest = hashlib.file_digest(f, 'sha256').hexdigest()
        after = p.stat()
        if key != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
            raise ValueError('Artifact changed while hashing: ' + str(p))
        cache[key] = digest
    return cache[key]


def bind(p, expected=None):
    digest = sha(p)
    if expected is not None and digest != expected:
        raise ValueError('Artifact hash mismatch: ' + str(p))
    name = str(p.relative_to(ROOT))
    if name in records and records[name] != digest:
        raise ValueError('Conflicting artifact binding: ' + name)
    records[name] = digest


results = {}
for family, groups_expected in FAMILIES.items():
    folder = ROOT / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if value.get('passed') is not True or len(value['stages']) != 4*groups_expected:
        raise ValueError('Incomplete validation: ' + family)
    bind(report)
    for name, expected in value['source_and_binary_hashes'].items():
        bind(ROOT / name, expected)
    groups = {}
    for stage in value['stages']:
        mode = stage['mode']
        key = (stage.get('source'), stage.get('copy', 1))
        group = groups.setdefault(key, {})
        if mode not in MODES or mode in group:
            raise ValueError('Unexpected or duplicated validation mode')
        stem = f'{key[0]}_copy{key[1]}_{mode}' if key[0] else mode
        p = folder / (stem + '.json')
        payload = folder / (stem + '.json.bin')
        log = folder / (stem + '.log')
        bind(p, stage['report_sha256'])
        bind(payload, stage['payload_sha256'])
        bind(log, stage['log_sha256'])
        current = json.loads(p.read_text())
        if current.get('passed') is not True:
            raise ValueError('Failed device report')
        if 'result' in stage and current != stage['result']:
            raise ValueError('Nested report mismatch')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Missing full sanitizer receipt')
        if 'plan_sha256' in stage:
            bind(folder / (stem + '.json.plan.bin'), stage['plan_sha256'])
        if stage.get('converted_source15_sha256'):
            bind(folder / (stem + '.json.source15.i64le'), stage['converted_source15_sha256'])
        group[mode] = (current, stage['payload_sha256'], stage.get('plan_sha256'), stage.get('converted_source15_sha256'))
    if len(groups) != groups_expected:
        raise ValueError('Wrong validation group count')
    for group in groups.values():
        if set(group) != MODES or any(v != group['memcheck'] for v in group.values()):
            raise ValueError('Nonidentical replay')
    results[family] = next(iter(groups.values()))['memcheck'][0]
    print(f'{family}: {len(value["stages"])} stages and all bindings passed', flush=True)

first = results['vector_parent_y_cartan_wedge_v1']
mixed = results['vector_parent_mixed_kernel_v1']
image = results['vector_parent_redefinition_y_wedge_v1']
chain = results['vector_parent_redefinition_chain_v1']
if first['source_ranks'] != [13]*3 or first['wedge_ranks'] != [8]*3 or first['nullity'] != 5:
    raise ValueError('First kernel premise')
if mixed['X_source_rank'] != 4 or mixed['mixed_ranks'] != [4]*3 or mixed['nullity'] != 5:
    raise ValueError('Mixed kernel premise')
if image['source_ranks'] != [6]*3 or image['wedge_ranks'] != [5]*3 or image['nullity'] != 1:
    raise ValueError('Redefinition image premise')
if (chain['chain_bad'] or chain['ratio_numerator'] != -5 or chain['ratio_denominator'] != 1
        or chain['chain_checks'] != 6*chain['ambient_rows'] or not chain['chain_controls']
        or not chain['abstract_redefinition_chain_verified']):
    raise ValueError('Normalized chain premise')
for family in ('vector_parent_highest_embedding_v1', 'vector_parent_y_remaining_copies_v1',
               'vector_parent_x_copies_v1', 'vector_parent_redefinition_highest_v1',
               'spinor_y_noncartan_highest_v1', 'spinor_redefinition_x_highest_v1',
               'vector_parent_y_mixed_images_v1', 'vector_parent_redefinition_x_images_v1'):
    # Every group has already been checked above; each producer fails its pass
    # flag for nonzero raising residuals. The representative gives a scope guard.
    if results[family]['raising_bad'] != [0]*5:
        raise ValueError('Highest-vector premise')
proof = ROOT / 'docs/adynkra-11d-vector-parent-leading-complex-proof-20260912.md'
bind(proof)
bind(Path(__file__).resolve())
output = ROOT / 'results/vector_parent_leading_complex_v1/report.json'
output.parent.mkdir(exist_ok=True)
value = {
    'passed': True,
    'schema': 'vector-parent-leading-complex-exactness-v1',
    'domain': 'Zero spacetime momentum; equivariant V-valued exterior operator symbols at degrees15,16,17; explicit Chevalley/PBW coupling convention',
    'complex_dimensions': [6, 17, 34],
    'incoming_rank': 5, 'outgoing_rank': 12, 'middle_kernel_dimension': 5,
    'middle_cohomology_dimension': 0,
    'incoming_normalization': '(5 B_X, B_Y)',
    'exactness_argument': 'Full chain inclusion plus certified Y-image rank5 and certified middle-kernel dimension5; see bound proof',
    'validation_families': len(FAMILIES),
    'validation_stages': 4*sum(FAMILIES.values()),
    'artifacts': dict(sorted(records.items())),
    'Cartesian_normalization_joined': False,
    'momentum_dependent_completion_verified': False,
    'unrestricted_nonexistence_proved': False,
    'off_shell_irreducibility_proved': False,
    'main_84_suite_index_modified': False,
}
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different existing seal')
else:
    temporary = output.with_suffix('.json.tmp')
    temporary.write_text(encoded)
    temporary.replace(output)
print('LEADING_COMPLEX_SEALED', sha(output), 'artifacts', len(records))
