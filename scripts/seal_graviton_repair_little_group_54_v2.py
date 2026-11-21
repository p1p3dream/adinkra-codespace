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

prior_path = ROOT / 'results/graviton_repair_target_seeds_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('graviton_repair_little_group_54_v2',):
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
bind(ROOT/'docs/adynkra-11d-graviton-repair-little-group-54-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/graviton_repair_little_group_54_v2/device.json').read_text())
expected={'passed':True,'bad':0,'gather_bad':0,'highest_bad':0,'nonzero_54_vectors':8,'short_root_checks':824186,'positive_long_root_checks':4858016,'mutation_terms':226,'max_abs':8533644,'max_raw':345814560,'source_intertwiners_joined':False,'constraint_kernel_conditions_solved':False,'irreducibility_proved':False}
if r!=expected:raise ValueError('Unexpected ray target certificate')
for name in ('cuda/graviton_repair_little_group_54_v1.cu','scripts/run_graviton_repair_little_group_54_v1.py'):
    bind(ROOT/name)
for path in (ROOT/'results/graviton_repair_little_group_54_v1').iterdir():
    if path.is_file():bind(path)
value={'passed':True,'schema':'graviton-repair-little-group-54-v2','receipt_kind':'Exact ray target vectors; failed sign-mask diagnostic retained but not promoted','new_gpu_validation_stages':4,'nonzero_54_vectors':8,'source_intertwiners_joined':False,'constraint_kernel_conditions_solved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}

output=ROOT/'results/graviton_repair_little_group_54_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('GRAVITON_REPAIR_LITTLE_GROUP_54_SEALED', bind(output), 'artifacts', len(value['artifacts']))
