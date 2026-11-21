#!/usr/bin/env python3
"""Bind the complete metric gauge and target tensor bases."""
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

prior_path = ROOT / 'results/first_momentum_metric_homotopy_inventory_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('first_momentum_metric_gauge_basis_v2','first_momentum_metric_target_basis_v1','metric_tensor_combinatorics_benchmark_v4','metric_tensor_combinatorics_benchmark_v3_debug','metric_tensor_independent_minor_guard_v1'):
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
bind(ROOT/'docs/adynkra-11d-first-momentum-metric-tensor-basis-contract-20260913.md')
bind(ROOT/'docs/adynkra-11d-first-momentum-metric-tensor-basis-proof-20260913.md')
for name in ('cuda/first_momentum_metric_gauge_basis.cu','scripts/run_first_momentum_metric_gauge_basis.py','results/first_momentum_metric_gauge_basis_v1/probe','results/first_momentum_metric_gauge_basis_v1/memcheck.log','results/first_momentum_metric_gauge_basis_v1/run.log'):
    bind(ROOT/name)
for version in ('','_v2','_v3'):
    family='metric_tensor_combinatorics_benchmark'+(version or '_v1')
    bind(ROOT/('cuda/metric_tensor_combinatorics_benchmark'+version+'.cu'))
    bind(ROOT/('scripts/run_metric_tensor_combinatorics_benchmark'+version+'.py'))
    for name in ('probe','memcheck.log','memcheck.json','memcheck.json.bin','run.log'):
        bind(ROOT/'results'/family/name)
bind(Path(__file__).resolve())
for family, ambient, ideal, quotient, inverse_checks in (
    ('first_momentum_metric_gauge_basis_v2',22,3,19,968),
    ('first_momentum_metric_target_basis_v1',49,17,32,4802)):
    r=json.loads((ROOT/'results'/family/'device.json').read_text())
    expected={'bad':0,'ambient_rank':ambient,'ideal_rank':ideal,'quotient_basis_dimension':quotient,'minor_residuals':0,'minor_inverse_checks':inverse_checks,'unspanned_sample_tail_entries':0}
    if any(r[k]!=v for k,v in expected.items()) or not r['minor_determinant_mod_65521']:
        raise ValueError('Unexpected tensor basis')
r=json.loads((ROOT/'results/metric_tensor_combinatorics_benchmark_v4/device.json').read_text())
expected={'bad':0,'attachment_checks':76,'matching_checks':231,'gauge_partition_checks':90,'target_partition_checks':30,'broken_sign_controls':90}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected combinatorics')
r=json.loads((ROOT/'results/metric_tensor_independent_minor_guard_v1/device.json').read_text())
expected={'bad':0,'catalog_checks':810,'catalog_residuals':0,'gauge_minor_checks':484,'gauge_minor_residuals':0,'target_minor_checks':2401,'target_minor_residuals':0,'independent_partition_minor_replay_verified':True}
if any(r[k]!=v for k,v in expected.items()):raise ValueError('Missing independent minor replay')
value={'passed':True,'schema':'first-momentum-metric-tensor-bases-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':20,'complete_metric_gauge_tensor_basis_verified':True,'complete_metric_target_tensor_basis_verified':True,'differential_matrix_constructed':False,'global_gauge_witness_constructed':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/first_momentum_metric_tensor_bases_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('METRIC_TENSOR_BASES_SEALED', bind(output), 'artifacts', len(value['artifacts']))
