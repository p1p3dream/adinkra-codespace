#!/usr/bin/env python3
"""Bind the bosonic-background local Noether identity through one gravitino."""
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

prior_path = ROOT / 'results/offshell_f2_fermion_ward_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('curvature_einstein_spinor_identity_v1','covariant_gravitino_transformation_join_v1','flux_susy_parameter_jet_v1','flux_derivative_noether_v1'):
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
 'adynkra-11d-curvature-einstein-spinor-contract-20260913.md',
 'adynkra-11d-curvature-einstein-spinor-proof-20260913.md',
 'adynkra-11d-covariant-gravitino-transformation-contract-20260913.md',
 'adynkra-11d-covariant-gravitino-transformation-proof-20260913.md',
 'adynkra-11d-flux-susy-parameter-jet-contract-20260913.md',
 'adynkra-11d-flux-susy-parameter-jet-proof-20260913.md',
 'adynkra-11d-flux-derivative-noether-contract-20260913.md',
 'adynkra-11d-flux-derivative-noether-proof-20260913.md',
 'adynkra-11d-bosonic-background-local-noether-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
def result(family):
    return json.loads((ROOT/'results'/family/'device.json').read_text())
r=result('curvature_einstein_spinor_identity_v1')
if r['curvature_symmetry_residuals'] or r['basis_independence_residuals'] or r['Einstein_spinor_residuals'] or r['Einstein_spinor_identity_checks']!=13629440 or r['curvature_basis_dimension']!=1210:
    raise ValueError('Curvature identity incomplete')
r=result('covariant_gravitino_transformation_join_v1')
if not r['covariant_ansatz_matches'] or r['metric_ansatz_residuals'] or r['flux_ansatz_residuals'] or r['sixFB_connection_rank5_rank3_coefficients']!=[-3,1,-2] or r['metric_coefficient_checks']!=8177664 or r['flux_coefficient_checks']!=3717120:
    raise ValueError('Covariant transformation join incomplete')
r=result('flux_susy_parameter_jet_v1')
if r['parameter_jet_residuals'] or r['parameter_jet_coefficient_checks']!=40888320 or r['sixFB_connection_coefficient']!=-3:
    raise ValueError('Parameter derivative cancellation incomplete')
r=result('flux_derivative_noether_v1')
if r['decomposition_residuals'] or r['first_jet_coefficient_checks']!=40888320 or r['exterior_divergence_jet_counts']!=[2310,1320]:
    raise ValueError('Flux derivative decomposition incomplete')
value={
    'passed':True,
    'schema':'bosonic-background-local-noether-v1',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':16,
    'local_susy_Noether_identity_through_one_gravitino_by_written_assembly':True,
    'bosonic_background_arbitrary_not_on_shell':True,
    'spacetime_dependent_supersymmetry_parameter':True,
    'Bianchi_identity_dF_zero_used':True,
    'bosonic_or_fermionic_Euler_equations_imposed':False,
    'higher_fermion_Noether_terms_verified':False,
    'quartic_fermion_completion_verified':False,
    'full_offshell_supersymmetry_algebra_closure_verified':False,
    'published_pure_spinor_interaction_join_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/bosonic_background_local_noether_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('BOSONIC_BACKGROUND_LOCAL_NOETHER_SEALED', bind(output), 'artifacts', len(value['artifacts']))
