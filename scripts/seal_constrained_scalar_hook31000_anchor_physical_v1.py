#!/usr/bin/env python3
"""Bind the bounded physical convention join for the hook anchors."""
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

prior_path=ROOT/'results/constrained_scalar_hook31000_anchor_v1/sealed_report.json'
prior=json.loads(prior_path.read_text())
if not prior['passed']: raise ValueError('Prior failed')
bind(prior_path)
for name,digest in prior['artifacts'].items(): bind(ROOT/name,digest)
for family in ('constrained_scalar_hook31000_anchor_physical_v1',):
    folder = ROOT / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if not value['passed'] or [s['mode'] for s in value['stages']] != ['memcheck', 'synccheck', 'normal', 'replay']:
        raise ValueError('Missing validation')
    bind(report)
    for name, digest in value['source_and_binary_hashes'].items():
        bind(ROOT / name, digest)
    for stage in value['stages']:
        for ext, key in (('.json', 'report_sha256'), ('.log', 'log_sha256'), ('.json.bin', 'payload_sha256')):
            bind(folder / (stage['mode'] + ext), stage[key])
bind(ROOT/'docs/constrained-construction-hook31000-anchor-physical-proof-20260913.md')

bind(ROOT/'docs/constrained-construction-hook31000-anchor-physical-contract-20260913.md')
bind(ROOT/'results/constrained_scalar_hook31000_anchor_physical_v1/preflight.json')
bind(ROOT/'results/constrained_scalar_hook31000_anchor_physical_v1/preflight.json.bin')
basis_folder=ROOT/'results/h_spinor_1760_physical_join_v1'
basis_path=basis_folder/'report.json'
basis=json.loads(basis_path.read_text())
if not basis['passed']: raise ValueError('Basis failed')
bind(basis_path)
for item in basis['sources']+basis['historical_sources']+basis['artifacts']:
    bind(ROOT/item['path'],item['sha256'])
bind(basis_folder/'physical_join',basis['binary_sha256'])
bind(Path(__file__).resolve())
out=ROOT/'results/constrained_scalar_hook31000_anchor_physical_v1/sealed_report.json'
value={'passed':True,'bounded_physical_convention_joined':True,'physical_rows_completed':False,'full_source_extraction_constructed':False,'susy_join_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
out.write_text(json.dumps(value,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(out.read_bytes()).hexdigest()}))
