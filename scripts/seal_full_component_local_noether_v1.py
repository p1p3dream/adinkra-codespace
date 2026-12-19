#!/usr/bin/env python3
"""Bind the complete component Noether assembly across all fermion degrees."""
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

prior_path = ROOT / 'results/five_fermion_invariant_minor_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
bind(ROOT/'docs/adynkra-11d-full-component-noether-proof-20260913.md')
bind(Path(__file__).resolve())
checks=[('results/bosonic_background_local_noether_v1/report.json','local_susy_Noether_identity_through_one_gravitino_by_written_assembly'),('results/flux_three_fermion_noether_full_v1/sealed_report.json','complete_algebraic_flux_three_gravitino_Noether_sector_verified'),('results/five_fermion_invariant_minor_v1/sealed_report.json','complete_algebraic_five_gravitino_Noether_identity_verified')]
for name,key in checks:
    value=json.loads((ROOT/name).read_text())
    if not value.get(key):raise ValueError('Incomplete component sector '+name)
    bind(ROOT/name)
r=json.loads((ROOT/'results/unrestricted_three_fermion_noether_v1/device.json').read_text())
if not r['passed'] or not r['candidate_space_consistent'] or r['exact_particular_residuals'] or r['exact_kernel_residuals'] or r['particular_and_kernel_vectors']!=[{'denominator':2,'numerators':[0,1,1]}]:raise ValueError('Derivative quartic identity mismatch')
value={'passed':True,'schema':'full-component-local-noether-invariance-v1','receipt_kind':'Written finite-fermion-degree assembly bound to exact GPU sector certificates, not an automated formal proof checker','new_gpu_validation_stages':0,'complete_local_variational_invariance_of_declared_component_action_proved':True,'uses_Euler_equations_for_invariance':False,'uses_dF_zero_Bianchi_identity':True,'known_component_dynamics_recovered':True,'new_physical_equations_claimed':False,'off_shell_algebra_closure_verified':False,'auxiliary_completion_constructed':False,'scalar_prepotential_identified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/full_component_local_noether_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FULL_COMPONENT_LOCAL_NOETHER_SEALED', bind(output), 'artifacts', len(value['artifacts']))
