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

prior_path = ROOT / 'results/leading_source_global_comparison_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('finite_susy_comparison_homotopy_benchmark_v1',):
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
for note in ('adynkra-11d-finite-susy-comparison-homotopy-20260913.md','adynkra-11d-finite-susy-comparison-homotopy-benchmark-proof-20260913.md'):
    bind(ROOT/'docs'/note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/finite_susy_comparison_homotopy_benchmark_v1/device.json').read_text())
expected={'bad':0,'overflow':0,'coefficient_checks':7676928,'tail_residuals':0,'chain_residuals':0,'square_residuals':0,'transfer_residuals':0,'homotopy_residuals':0,'supercharge_algebra_residuals':0,'wrong_charge_sign_controls':48,'wrong_homotopy_sign_controls':112,'nonzero_homotopy_coefficients':32,'nonzero_transferred_charge_coefficients':16}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected benchmark')
value={'passed':True,'schema':'finite-susy-comparison-homotopy-benchmark-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':4,'finite_generator_comparison_circuit_derived':True,'nonzero_transfer_benchmark_verified':True,'eleven_dimensional_homotopy_coefficient_replay':False,'full_higher_coherence_verified':False,'published_source_conventions_joined':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/finite_susy_comparison_homotopy_benchmark_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FINITE_SUSY_COMPARISON_HOMOTOPY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
