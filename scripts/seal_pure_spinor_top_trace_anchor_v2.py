#!/usr/bin/env python3
"""Bind the exact top-trace exterior inventory."""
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

prior_path=ROOT/'results/pure_spinor_top_trace_inventory_v2/sealed_report.json'
prior=json.loads(prior_path.read_text())
if not prior['passed']: raise ValueError('Prior failed')
bind(prior_path)
for name,digest in prior['artifacts'].items(): bind(ROOT/name,digest)
for family in ('pure_spinor_top_trace_anchor_v2',):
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
bind(ROOT/'docs/adynkra-11d-pure-spinor-top-trace-anchor-rejection-20260913.md')
for name in ('cuda/pure_spinor_top_trace_anchor_v1.cu','results/pure_spinor_top_trace_anchor_v1/device.json','results/pure_spinor_top_trace_anchor_v1/device.json.bin'): bind(ROOT/name)
bind(ROOT/'docs/adynkra-11d-pure-spinor-top-trace-contract-20260913.md')
bind(Path(__file__).resolve())
out=ROOT/'results/pure_spinor_top_trace_anchor_v2/sealed_report.json'
value={'passed':True,'single_coefficient_selector_rejected':True,'trace_functional_constructed':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
out.write_text(json.dumps(value,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(out.read_bytes()).hexdigest()}))
