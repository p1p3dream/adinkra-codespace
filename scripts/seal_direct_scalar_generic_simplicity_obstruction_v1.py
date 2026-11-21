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

prior_path = ROOT / 'results/smaller_graviton_two_constraints_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('fock_little_group_scalar_spectrum_v1','fock_little_group_scalar_spectrum_v2','graviton_single_charge_shell_minors_v1'):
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
bind(ROOT/'docs/adynkra-11d-direct-scalar-generic-irreducibility-obstruction-20260913.md')
bind(Path(__file__).resolve())
c=json.loads((ROOT/'results/fock_little_group_scalar_spectrum_v2/device.json').read_text())
if c['irreducible_channels']!=27 or c['repeated_channels'] or c['distinct_D5_types']!=23 or c['cross_shell_isotypic_pairs']:raise ValueError('Isotypic completeness guard')
m=json.loads((ROOT/'results/graviton_single_charge_shell_minors_v1/device.json').read_text())
if m['inverse_checks']!=1458 or [r['determinant_mod_prime'] for r in m['shells']]!=[44996,58750,35665,60480,17844,17844,17844,17844,17844]:raise ValueError('Minor guard')
value={'passed':True,'schema':'direct-scalar-generic-simplicity-obstruction-v1','receipt_kind':'Exact character and integer-minor certificates plus written formal-lift corollary','new_gpu_validation_stages':12,'generic_complex_super_little_group_category':True,'homogeneous_13_parameter_direct_embedding_generically_simple_excluded':True,'undressed_regular_formal_direct_scalar_embedding_generically_simple_excluded_by_written_corollary':True,'all_parent_classes_excluded':False,'gauge_subquotients_excluded':False,'null_only_representations_excluded':False,'local_indecomposability_excluded':False,'off_shell_supergravity_excluded':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/direct_scalar_generic_simplicity_obstruction_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('DIRECT_SCALAR_GENERIC_SIMPLICITY_OBSTRUCTION_SEALED',bind(output),'artifacts',len(value['artifacts']))
