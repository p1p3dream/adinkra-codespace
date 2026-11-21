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

prior_path = ROOT / 'results/scalar_120_trace_gauge_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_120_mass_shell_factor_v1',):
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
bind(ROOT/'docs/adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/scalar_120_mass_shell_factor_v1/device.json').read_text())
if r['bad'] or r['checks']!=3140062 or r['changed_constant_failures']!=480 or r['constant']!=-135135:raise ValueError('Factor guard')
value={'passed':True,'schema':'scalar-120-mass-shell-factor-v1','receipt_kind':'Exact removable momentum factor with written global extension','new_gpu_validation_stages':4,'removed_p_squared_power':4,'new_weighted_D_degree':32,'original_operator_zero_on_null_cone':True,'reduced_operator_polynomial_local':True,'trace_inclusive_metric_gauge_identity_preserved':True,'generic_rank120_image_preserved':True,'maximal_common_factor_proved':False,'null_rank_computed':False,'null_physical_cohomology_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/scalar_120_mass_shell_factor_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('SCALAR_120_MASS_SHELL_FACTOR_SEALED',bind(output),'artifacts',len(value['artifacts']))
