#!/usr/bin/env python3
"""Bind the leading boson-input coaction homotopy inventory."""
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

prior_path = ROOT / 'results/leading_boson_coaction_inventory_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('leading_boson_coaction_homotopy_v1',):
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
bind(ROOT/'docs/adynkra-11d-leading-boson-coaction-homotopy-proof-20260913.md')
bind(ROOT/'scripts/decode_leading_boson_coaction_witness_v1.py')
bind(ROOT/'results/leading_boson_coaction_homotopy_v1/rational_witness.json')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/leading_boson_coaction_homotopy_v1/device.json').read_text())
expected={'passed':True,'bad':0,'graph_count':297,'gauge_image_rank':27,'closed_rank':27,'minor_determinant':60525,'minor_checks':1458,'minor_residuals':0,'sample_tail_residuals':0,'solve_rank':27,'reconstruction_failures':0,'exact_checks':243,'exact_residuals':0,'bound_bits':125,'prime_count':9,'extra_checks':2048,'extra_residuals':0,'derivative_checks':2048,'derivative_residuals':0,'mutation_detected':1,'leading_boson_gauge_homotopy_verified':True,'momentum_dependent_coaction_verified':False,'irreducibility_proved':False}
if any(r.get(k)!=v for k,v in expected.items()):raise ValueError('Unexpected boson homotopy')
value={'passed':True,'schema':'leading-boson-coaction-global-homotopy-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':4,'global_leading_boson_gauge_homotopy_verified':True,'remaining_inequivalent_primitive_freedoms':2,'explicit_ideal_generator_coefficients_exported':False,'momentum_dependent_coaction_verified':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/leading_boson_coaction_homotopy_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LEADING_BOSON_COACTION_HOMOTOPY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
