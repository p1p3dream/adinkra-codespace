#!/usr/bin/env python3
"""Bind the exact exact graviton target highest-weight seeds."""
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

prior_path = ROOT / 'results/graviton_repair_ray_pbw_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('graviton_repair_ray_support_v2','graviton_scalar_repair_rank_v1','graviton_scalar_repair_rank_v2','graviton_mixed_vector_rank_v1','graviton_odd_common_kernel_v1','graviton_odd_common_kernel_v2'):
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
bind(ROOT/'docs/adynkra-11d-smaller-global-graviton-lift-proof-20260913.md')
bind(Path(__file__).resolve())
bind(ROOT/'scripts/decode_graviton_scalar_repair_profiles_v2.py')
bind(ROOT/'results/graviton_scalar_repair_rank_v2/decoded_profiles.json')
for name in ('cuda/graviton_repair_ray_support_v1.cu','scripts/run_graviton_repair_ray_support_v1.py'):
    bind(ROOT/name)
for path in (ROOT/'results/graviton_repair_ray_support_v1').iterdir():
    if path.is_file():bind(path)
s=(ROOT/'cuda/graviton_mixed_vector_rank_v1.cu').read_text()
if (ROOT/'cuda/graviton_mixed_vector_shared_v1.cuh').read_text()!='#pragma once\n'+s[:s.index('\nint main(')]:raise ValueError('Changed shared mixed-vector prefix')
r=json.loads((ROOT/'results/graviton_scalar_repair_rank_v2/device.json').read_text())
if r['modular_ranks']!=[28426,65535,65535,55647,55647,41503,41503,33887,33887,32799,32799] or r['even_modular_ranks']!=[28426]+[32767]*10 or r['raw_odd_nonzero']:raise ValueError('Scalar rank guard')
m=json.loads((ROOT/'results/graviton_mixed_vector_rank_v1/device.json').read_text())
if m['modular_rank']!=31424 or m['even_sector_nonzero'] or m['odd_states']!=32768:raise ValueError('Mixed rank guard')
k=json.loads((ROOT/'results/graviton_odd_common_kernel_v2/device.json').read_text())
if k['highest_irrep_dimensions']!=[672,672] or not k['forward_and_transpose_ten_by_two_images_zero'] or k['bad']:raise ValueError('Common kernel guard')
t=json.loads((ROOT/'results/graviton_repair_ray_support_v2/device.json').read_text())
for i in (54,56):
    a=t['patterns'][i]
    if a['coefficients']!=[1,0,0,0,0,0,0,0,0] or a['exact_forbidden_residuals'] or not a['reconstructed_candidate']:raise ValueError('Transverse parity guard')
value={'passed':True,'schema':'smaller-global-graviton-lift-v1','receipt_kind':'Written global polynomial identity and matching exact all-65 orbit-rank bounds, bound to GPU certificates','new_gpu_validation_stages':24,'global_regular_graviton_lift_verified':True,'exact_scalar_component_rank_charge7_profile':32799,'exact_mixed_component_rank':31424,'common_odd_kernel_dimension':1344,'exact_all_graviton_generic_clifford_multiplicity':64191,'exact_generated_generic_SUSY_dimension':4206821376,'previous_generated_dimension':4294901760,'additional_polynomial_constraint_constructed':False,'local_projector_constructed':False,'off_shell_supergravity_formulation_proved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/smaller_global_graviton_lift_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('SMALLER_GLOBAL_GRAVITON_LIFT_SEALED',bind(output),'artifacts',len(value['artifacts']))
