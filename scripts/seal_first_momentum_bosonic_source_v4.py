#!/usr/bin/env python3
"""Bind the complete constructive leading gauge-tensor basis."""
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

prior_path = ROOT / 'results/first_momentum_bosonic_source_probe_v3/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('pure_spinor_two_coordinate_strata_v1','first_momentum_bosonic_source_probe_v4'):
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
bind(ROOT/'docs/adynkra-11d-first-momentum-bosonic-source-circuit-20260913.md')
bind(ROOT/'docs/adynkra-11d-first-momentum-bosonic-source-probe-proof-20260913.md')
bind(ROOT/'docs/adynkra-11d-first-momentum-source-control-audit-20260913.md')
bind(ROOT/'docs/adynkra-11d-pure-spinor-seed-coverage-audit-20260913.md')
bind(ROOT/'docs/adynkra-11d-published-metric-first-momentum-contract-20260913.md')
for name in ('cuda/published_metric_first_momentum_probe.cu','cuda/first_momentum_bosonic_source_shared_v3.cuh','scripts/run_published_metric_first_momentum_probe.py','results/published_metric_first_momentum_probe_v1/probe','results/published_metric_first_momentum_probe_v1/memcheck.json','results/published_metric_first_momentum_probe_v1/memcheck.json.bin','results/published_metric_first_momentum_probe_v1/memcheck.log','results/published_metric_first_momentum_probe_v1/run.log'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/first_momentum_bosonic_source_probe_v4/device.json').read_text())
expected={'bad':0,'closure_checks':2541,'closure_residuals':0,'nonzero_right_sides':1743,'targeted_nonzero_channels':1743,'zero_rhs_channels_at_this_point':798,'nonzero_metric_rhs':707,'nonzero_threeform_rhs':1036,'mutation_controls':2531,'coefficient_queries':15932,'nonzero_path_coefficients':[4086,4315,1699],'field_FB_entry_checks':28621824,'max_FB_support':11,'global_coefficient_coverage':False}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected first-momentum result')
value={'passed':True,'schema':'first-momentum-bosonic-source-probe-v4','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':8,'separate_metric_and_threeform_nonzero_coverage':True,'raw_coefficient_mutation_control_verified':True,'explicit_first_momentum_bosonic_circuit_derived':True,'targeted_pure_spinor_point_closure_verified':True,'global_coefficient_coverage':False,'published_theta_five_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/first_momentum_bosonic_source_probe_v4/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FIRST_MOMENTUM_BOSONIC_SOURCE_SEALED', bind(output), 'artifacts', len(value['artifacts']))
