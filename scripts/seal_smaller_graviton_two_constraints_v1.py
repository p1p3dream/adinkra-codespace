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

prior_path = ROOT / 'results/smaller_global_graviton_lift_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('momentum_quartic_scalar_seed_v1','momentum_quartic_scalar_spectrum_v1','smaller_graviton_constraint_gate_v1'):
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
bind(ROOT/'docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md')
bind(Path(__file__).resolve())
for shared,source in (('graviton_repair_ray_pbw_shared_v2.cuh','graviton_repair_ray_pbw_v2.cu'),('momentum_quartic_scalar_spectrum_shared_v1.cuh','momentum_quartic_scalar_spectrum_v1.cu')):
    s=(ROOT/'cuda'/source).read_text()
    if (ROOT/'cuda'/shared).read_text()!='#pragma once\n'+s[:s.index('\nint main(')]:raise ValueError('Changed shared prefix')
r=json.loads((ROOT/'results/smaller_graviton_constraint_gate_v1/device.json').read_text())
if r['exact_additional_constraint_rank']!=1344 or r['product_residuals']!=[0,0,0] or r['product_checks']!=[188672,368144,458944] or r['old_top_repair_failures']!=116736:raise ValueError('Constraint product guard')
s=json.loads((ROOT/'results/momentum_quartic_scalar_spectrum_v1/device.json').read_text())
if s['common_672_eigenvalues']!=[-5280,-5280] or s['complement_eigenvalues']!=[960,960] or s['polynomial_bad'] or s['charge_bad']:raise ValueError('Spectrum guard')
value={'passed':True,'schema':'smaller-graviton-two-polynomial-constraints-v1','receipt_kind':'Written global polynomial identities and exact generic presentation bound to GPU certificates','new_gpu_validation_stages':12,'additional_polynomial_constraint_constructed_by_normalized_irreducible_intertwiner':True,'additional_constraint_weighted_degree':48,'additional_constraint_generic_rank':1344,'generic_common_kernel_equals_generated_graviton_module':True,'exact_generic_clifford_multiplicity':64191,'exact_generic_SUSY_dimension':4206821376,'full_B_tensor_table_expanded':False,'all_singular_fiber_equalities_proved':False,'local_projector_constructed':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/smaller_graviton_two_constraints_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('SMALLER_GRAVITON_TWO_CONSTRAINTS_SEALED',bind(output),'artifacts',len(value['artifacts']))
