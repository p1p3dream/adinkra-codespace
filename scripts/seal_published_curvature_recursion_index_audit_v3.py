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

prior_path = ROOT / 'results/published_curvature_recursion_index_audit_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('published_curvature_recursion_index_audit_v3',):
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
bind(ROOT/'docs/adynkra-11d-published-curvature-vertex-propagation-proof-20260913.md')
for name in ('main.tex','superfields.txt','superfields_expanded.txt','arxiv_2305_19898v1_source.tar'):
    bind(ROOT/'results/published_threeform_source_evidence_v1'/name)
bind(Path(__file__).resolve())
r=json.loads((ROOT/'results/published_curvature_recursion_index_audit_v3/device.json').read_text())
for key in ('bad','bianchi_equal_failures','omega_fourfold_failures','connection_identity_failures','spinor_symmetry_failures','expanded_ancillary_failures'):
    if r[key]:raise ValueError('Index audit residual '+key)
if r['tensor_checks']!=18585600 or r['indexed_checks']!=18585600 or r['omega_literal_failures']!=285120 or r['connection_ancillary_failures']!=285120 or r['bianchi_four_R_failures']!=285120 or r['bianchi_quarter_R_failures']!=285120:raise ValueError('Index audit counts')
if r['gamma_product_checks']!=3717120 or r['gamma_product_failures'] or r['gamma_product_controls']!=80960:raise ValueError('Gamma product guard')
value={'passed':True,'schema':'published-curvature-recursion-index-audit-v3','theta_five_R_branch_propagation_by_written_proof':True,'complete_antisymmetric_gamma_products_verified':True,'receipt_kind':'Exact indexed audit of archived v1 source formulas','new_gpu_validation_stages':4,'displayed_torsion_curvature_bianchi_verified':True,'indexed_theta_one_connection_recurrence_verified':True,'literal_ancillary_curvature_term_fails_connection_equation':True,'required_to_literal_curvature_ratio':4,'archived_typed_and_expanded_ancillary_agree':True,'author_confirmed_erratum':False,'entire_journal_version_reviewed':False,'full_source_phase_join_verified':False,'all_higher_ancillary_terms_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/published_curvature_recursion_index_audit_v3/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded=json.dumps(value,indent=2)+'\n'
if output.exists():
    if output.read_text()!=encoded:raise ValueError('Refusing changed seal')
else:
    tmp=output.with_suffix('.json.tmp');tmp.write_text(encoded);tmp.replace(output)
print('PUBLISHED_CURVATURE_RECURSION_INDEX_SEALED',bind(output),'artifacts',len(value['artifacts']))
