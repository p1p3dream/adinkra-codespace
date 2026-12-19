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

prior_path = ROOT / 'results/scalar_120_mass_shell_factor_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_120_null_symbol_v2','scalar_120_null_symbol_v3'):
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
for rejected in (ROOT/'results/scalar_120_null_symbol_v1').iterdir():
    if rejected.is_file():bind(rejected)
bind(ROOT/'cuda/scalar_120_null_symbol_v1.cu')
bind(ROOT/'scripts/run_scalar_120_null_symbol_v1.py')
bind(ROOT/'docs/adynkra-11d-scalar-120-null-symbol-proof-20260913.md')
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/scalar_120_null_symbol_v3/device.json').read_text())
if r['bad'] or r['word_checks']!=16777216 or r['normal_form_checks']!=65536 or r['inverse_checks']!=131072 or r['mutation_failures']!=256 or r['content']!=68497228800 or r['trace']!=-512 or r['modular_rank']!=256:raise ValueError('Null symbol guard')
value={'passed':True,'schema':'scalar-120-null-symbol-v3','receipt_kind':'Exact active null numerator and written radical-layer reduction','new_gpu_validation_stages':8,'exact_active_numerator_rank':256,'exact_pointwise_null_superfield_rank':65536,'active_normal_form':'5 Gamma_star - 2 I','extra_p_squared_factor_excluded':True,'pointwise_image_equals_top_radical_layer':True,'physical_S_quotient_of_pointwise_image_excluded_in_stated_equivariant_category':True,'specialized_image_sheaf_computed':False,'null_gauge_complex_cohomology_verified':False,'off_shell_supergravity_formulation_proved':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/scalar_120_null_symbol_v3/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('SCALAR_120_NULL_SYMBOL_SEALED',bind(output),'artifacts',len(value['artifacts']))
