#!/usr/bin/env python3
"""Bind the bounded independent gravitino source point replay."""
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

prior_path = ROOT / 'results/mixed_degree_koszul_source_benchmark_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('gravitino_source_point_replay_v3',):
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
for note in (
 'adynkra-11d-gravitino-source-point-replay-contract-20260913.md',
 'adynkra-11d-gravitino-source-point-replay-v3-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/gravitino_source_point_replay_v3/device.json').read_text())
expected={'bad':0,'prime':65521,'pure_quadric_residuals':0,'catalog_residuals':0,'catalog_checks':41416,'output_checks':12657920,'closure_checks':1745920,'closure_residuals':0,'omitted_hf_control_residuals':0,'omitted_hf_changed_coefficients':4034712,'corrupted_coefficient_control_residuals':2,'shape_span_rank':2,'shape_augmented_rank':3}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Unexpected or incomplete point replay')
for version in (1,2):
    suffix='' if version==1 else '_v2'
    bind(ROOT/('cuda/gravitino_source_point_replay'+suffix+'.cu'))
    bind(ROOT/('scripts/run_gravitino_source_point_replay'+suffix+'.py'))
    folder=ROOT/('results/gravitino_source_point_replay_v'+str(version))
    for name in ('probe','memcheck.json','memcheck.json.bin','memcheck.log','run.log'):
        bind(folder/name)
value={
    'passed':True,
    'schema':'gravitino-source-point-replay-v3',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'bounded_pure_spinor_point_replay_verified':True,
    'global_polynomial_identity_verified':False,
    'full_gravitino_source_representative_expanded':False,
    'published_index_convention_derivation_complete':False,
    'normalized_superfield_comparison_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/gravitino_source_point_replay_v3/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('GRAVITINO_POINT_REPLAY_SEALED', bind(output), 'artifacts', len(value['artifacts']))
