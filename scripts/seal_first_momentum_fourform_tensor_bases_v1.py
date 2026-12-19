#!/usr/bin/env python3
"""Bind the complete four-form gauge and target tensor bases."""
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

prior_path = ROOT / 'results/first_momentum_form_normalization_audit_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('first_momentum_fourform_gauge_basis_v1','first_momentum_fourform_target_basis_v1','fourform_source_polynomial_fold_audit_v1'):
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
for name in ('docs/adynkra-11d-fourform-tensor-basis-contract-20260913.md','docs/adynkra-11d-fourform-tensor-basis-proof-20260913.md'):
    bind(ROOT/name)
for kind in ('gauge','target'):
    header=ROOT/('cuda/first_momentum_fourform_'+kind+'_basis_shared_v1.cuh')
    source=ROOT/('cuda/first_momentum_fourform_'+kind+'_basis_v1.cu')
    text=source.read_text()
    if header.read_text()!='#pragma once\n'+text[:text.index('int main')]:
        raise ValueError('Frozen header mismatch')
    bind(header)
bind(Path(__file__).resolve())
for family,ambient,ideal,quotient,checks in (('first_momentum_fourform_gauge_basis_v1',10,1,9,200),('first_momentum_fourform_target_basis_v1',32,11,21,2048)):
    r=json.loads((ROOT/'results'/family/'device.json').read_text())
    expected={'bad':0,'ambient_rank':ambient,'ideal_rank':ideal,'quotient_basis_dimension':quotient,'minor_residuals':0,'minor_inverse_checks':checks,'unspanned_sample_tail_entries':0}
    if any(r[k]!=v for k,v in expected.items()) or not r['minor_determinant_mod_65521']:
        raise ValueError('Unexpected tensor basis')
r=json.loads((ROOT/'results/fourform_source_polynomial_fold_audit_v1/device.json').read_text())
if any(r.get(k)!=v for k,v in {'bad':0,'fold_checks':7260,'fold_residuals':0,'valid_query_rows':488,'mutated_coefficient_residuals':1}.items()):
    raise ValueError('Unexpected source fold audit')
value={'passed':True,'schema':'first-momentum-fourform-tensor-bases-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker','new_gpu_validation_stages':12,'complete_fourform_gauge_tensor_basis_verified':True,'complete_fourform_target_tensor_basis_verified':True,'differential_matrix_constructed':False,'global_gauge_witness_constructed':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/first_momentum_fourform_tensor_bases_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FOURFORM_TENSOR_BASES_SEALED', bind(output), 'artifacts', len(value['artifacts']))
