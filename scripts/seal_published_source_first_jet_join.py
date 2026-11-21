#!/usr/bin/env python3
"""Bind the source-basis first-jet coefficient comparison."""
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

prior_path = ROOT / 'results/published_source_clifford_join_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('published_source_first_jet_join_v2',):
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
 'adynkra-11d-published-source-first-jet-join-contract-20260913.md',
 'adynkra-11d-published-source-first-jet-join-v2-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/published_source_first_jet_join_v2/device.json').read_text())
for key in ('bad','source_gamma_word_mismatches','bosonic_transformation_mismatches','fermionic_first_jet_mismatches'):
    if r[key]:
        raise ValueError('Nonzero first-jet residual: '+key)
expected={'tuple_checks':1023,'tuple_controls':2024,'source_gamma_word_checks':709632,'bosonic_transformation_checks':2601984,'fermionic_first_jet_checks':28621824,'nonzero_bf_fb_controls':[19712,503360]}
if any(r[k]!=v for k,v in expected.items()):
    raise ValueError('Incomplete first-jet coverage')
for name in ('cuda/published_source_first_jet_join.cu','scripts/run_published_source_first_jet_join.py','results/published_source_first_jet_join_v1/probe','results/published_source_first_jet_join_v1/memcheck.log','results/published_source_first_jet_join_v1/memcheck.json','results/published_source_first_jet_join_v1/memcheck.json.bin','results/published_source_first_jet_join_v1/run.log'):
    bind(ROOT/name)
value={
    'passed':True,
    'schema':'published-source-first-jet-join-v2',
    'receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages':4,
    'stated_source_basis_first_jet_coefficients_verified':True,
    'published_index_convention_derivation_complete':False,
    'rational_intertwiner_denominator':4,
    'normalized_superfield_comparison_verified':False,
    'irreducibility_proved':False,
    'artifacts':dict(sorted(records.items())),
}
output=ROOT/'results/published_source_first_jet_join_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('SOURCE_FIRST_JET_JOIN_SEALED', bind(output), 'artifacts', len(value['artifacts']))
