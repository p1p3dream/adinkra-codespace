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

prior_path = ROOT / 'results/graviton_homogeneous_repair_inventory_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('graviton_repair_target_seeds_v1',):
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
bind(ROOT/'docs/adynkra-11d-graviton-repair-target-seeds-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/graviton_repair_target_seeds_v1/device.json').read_text())
expected={'passed':True,'bad':0,'raising_bad':0,'gather_bad':0,'constructed':16,'exported_seeds':12,'raising_checks':1714788,'contraction_checks':24474,'mutation_terms':53,'max_abs':12600,'new_kernel_rank':51,'new_kernel_columns':52,'source_intertwiners_joined':False,'constraint_kernel_conditions_solved':False,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected target seed certificate')
value={'passed':True,'schema':'graviton-repair-target-highest-seeds-v1','receipt_kind':'Exact highest-weight vectors with integer residual verification and character completeness','new_gpu_validation_stages':4,'exported_seeds':12,'source_intertwiners_joined':False,'constraint_kernel_conditions_solved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}

output=ROOT/'results/graviton_repair_target_seeds_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('GRAVITON_REPAIR_TARGET_SEEDS_SEALED', bind(output), 'artifacts', len(value['artifacts']))
