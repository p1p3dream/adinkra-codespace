#!/usr/bin/env python3
"""Bind the pure primitive-scalar obstruction and h,h,psi cubic sector."""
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

prior_path = ROOT / 'results/exterior_bridge_and_h_a_gravitino_susy_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('primitive_scalar_graviton_raw_image_v1','primitive_scalar_kernel_q_support_v1','primitive_scalar_clifford_orientation_v1','threepoint_h_h_gravitino_susy_ward_v1','threepoint_second_gravitino_frame_v1'):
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
 'adynkra-11d-primitive-scalar-graviton-obstruction-proof-20260913.md',
 'adynkra-11d-primitive-scalar-matrix-orientation-proof-20260913.md',
 'adynkra-11d-h-h-gravitino-susy-contract-20260913.md',
 'adynkra-11d-h-h-gravitino-susy-proof-20260913.md',
 'adynkra-11d-second-gravitino-frame-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
def result(family):
    return json.loads((ROOT/'results'/family/'device.json').read_text())
ward=result('threepoint_h_h_gravitino_susy_ward_v1')
if ward['ward_residuals'] or ward['independent_integer_dot_mismatches'] or ward['Einstein_cubic_diffeomorphism_residuals'] or ward['complex_rows']!=7929856:
    raise ValueError('Incomplete h,h,psi witness')
q=result('primitive_scalar_kernel_q_support_v1')
for key in ('q_Omega_anticommutator_residuals','kernel_q_homogeneity_residuals','P_q_kernel_annihilator_residuals'):
    if q[key]:
        raise ValueError('Nonzero q-support residual')
expected=[0,16,0,560,1050,4368,3696,11440,0,11440,3696,4368,1050,560,0,16,0]
if q['matrix_checks']!=3140062 or q['kernel_q_dimensions']!=expected or sum(expected)!=42260:
    raise ValueError('Incomplete q-kernel support')
for i in (0,2,8,14,16):
    if q['kernel_q_support_entries'][i]:
        raise ValueError('Annihilator support exception')
o=result('primitive_scalar_clifford_orientation_v1')
if not o['passed'] or o['bad'] or o['generator_transpose_intertwiner_checks']!=2097152 or o['matrix_transpose_similarity_checks']!=3140062:
    raise ValueError('Orientation join missing')
raw=result('primitive_scalar_graviton_raw_image_v1')
if [s['nonzero_image'] for s in raw['stages']]!=[335616,0,791658]:
    raise ValueError('Raw graviton image mismatch')
value = {
    'passed': True,
    'schema': 'primitive-scalar-obstruction-and-h-h-susy-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 20,
    'PBW_storage': 'input-major A=O^T; original column kernel basis is JN',
    'exact_minimal_module_rank':23276,
    'exact_minimal_module_nullity':42260,
    'pure_Omega_undressed_graviton_formal_lift_excluded_by_written_proof':True,
    'exclusion_includes_all_regular_corrections_on_fixed_ray':True,
    'mixed_scalar_operators_excluded':False,
    'h_h_psi_susy_rows':7929856,
    'second_physical_gravitino_frame_verified':True,
    'all_cubic_susy_sectors_verified':False,
    'local_superfield_reduction_certified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output = ROOT / 'results/primitive_scalar_obstruction_and_h_h_susy_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('PRIMITIVE_SCALAR_OBSTRUCTION_AND_H_H_SUSY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
