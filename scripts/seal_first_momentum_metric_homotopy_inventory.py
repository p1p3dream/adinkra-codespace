#!/usr/bin/env python3
"""Bind the metric diagnostic and finite gauge-comparison inventory."""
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

prior_path = ROOT / 'results/first_momentum_bosonic_source_probe_v4/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('published_metric_first_momentum_probe_v2','first_momentum_metric_homotopy_inventory_v1'):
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
bind(ROOT/'docs/adynkra-11d-first-momentum-metric-inventory-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/first_momentum_metric_homotopy_inventory_v1/device.json').read_text())
expected={'bad':0,'weyl_residuals':0,'independent_dp_residuals':0,'catalog_residuals':0,'independent_dp_checks':116643,'multiplicities':[49,17,22,3,5,0,6,1,1,1,1],'target_quotient_dimension':32,'gauge_quotient_dimension':19,'predicted_gauge_image_rank':14,'global_gauge_witness_constructed':False}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected inventory')
r=json.loads((ROOT/'results/published_metric_first_momentum_probe_v2/device.json').read_text())
expected={'bad':0,'closure_checks':726,'candidate_closure_residuals':0,'nonzero_right_sides':707,'coefficient_rank':2,'augmented_rank':2,'candidate_metric_closure_verified':True,'full_published_source_comparison_verified':False}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected metric diagnostic')
value={'passed':True,'schema':'first-momentum-metric-homotopy-inventory-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':8,'finite_metric_comparison_inventory_verified':True,'bounded_printed_metric_closure_verified':True,'global_gauge_witness_constructed':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/first_momentum_metric_homotopy_inventory_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('METRIC_COMPARISON_INVENTORY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
