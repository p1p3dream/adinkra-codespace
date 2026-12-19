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

prior_path = ROOT / 'results/direct_scalar_generic_simplicity_obstruction_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_120_quotient_preflight_v1',):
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
for name in ('adynkra-11d-scalar-120-quotient-preflight-proof-20260913.md','adynkra-11d-h10-reference-clarification-20260913.md','adynkra-11d-gauge-subquotient-next-contract-20260913.md'):
    bind(ROOT/'docs'/name)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/scalar_120_quotient_preflight_v1/device.json').read_text())
if r['exact_quotient_clifford_rank']!=120 or r['nonzero_reference_image_cells']!=[136,0,912] or r['reference_image_modular_ranks']!=[28,0,120] or r['bad']:raise ValueError('Quotient preflight guard')
value={'passed':True,'schema':'scalar-120-quotient-preflight-v1','receipt_kind':'Exact generic projector/image and preliminary gauge-direction test','new_gpu_validation_stages':4,'generic_image_clifford_multiplicity':120,'generic_image_SUSY_dimension':7864320,'generic_complex_super_little_group_image_simple':True,'polynomial_FG_zero_by_written_homogenization':True,'transverse_graviton_image_nonzero':True,'ten_mixed_longitudinal_images_zero':True,'full_trace_inclusive_metric_gauge_test_verified':False,'null_physical_cohomology_verified':False,'finite_prepotential_gauge_resolution_constructed':False,'off_shell_supergravity_formulation_proved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/scalar_120_quotient_preflight_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('SCALAR_120_QUOTIENT_PREFLIGHT_SEALED',bind(output),'artifacts',len(value['artifacts']))
