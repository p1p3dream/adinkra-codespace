#!/usr/bin/env python3
"""Bind form inventories, failed source diagnostic, independent audits and held-out counterfactual."""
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

prior_path = ROOT / 'results/first_momentum_metric_global_comparison_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('first_momentum_threeform_homotopy_inventory_v1','first_momentum_fourform_homotopy_inventory_v1','published_threeform_first_momentum_probe_v1','published_threeform_first_momentum_audit_v1','published_threeform_first_momentum_audit_v2','published_threeform_first_momentum_audit_v3','threeform_curvature_factor_holdout_v1'):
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
for name in ('docs/adynkra-11d-first-momentum-form-inventories-proof-20260913.md','docs/adynkra-11d-threeform-curvature-normalization-audit-20260913.md'):
    bind(ROOT/name)
manifest=ROOT/'results/published_threeform_source_evidence_v1/source_manifest.json'
bind(manifest)
for name,digest in json.loads(manifest.read_text())['artifacts'].items():
    bind(ROOT/name,digest)
bind(Path(__file__).resolve())
def expect(family,values):
    r=json.loads((ROOT/'results'/family/'device.json').read_text())
    if any(r.get(k)!=v for k,v in values.items()):
        raise ValueError('Unexpected diagnostic: '+family)
expect('first_momentum_threeform_homotopy_inventory_v1',{'multiplicities':[96,34,43,5,10,1,3,1,1,1,1],'target_quotient_dimension':62,'gauge_quotient_dimension':38,'predicted_gauge_image_rank':29,'independent_dp_checks':116643,'weyl_residuals':0,'independent_dp_residuals':0,'catalog_residuals':0})
expect('first_momentum_fourform_homotopy_inventory_v1',{'multiplicities':[32,11,10,1,3,1,1,1,1,1,1],'target_quotient_dimension':21,'gauge_quotient_dimension':9,'predicted_gauge_image_rank':7,'independent_dp_checks':116643,'weyl_residuals':0,'independent_dp_residuals':0,'catalog_residuals':0})
expect('published_threeform_first_momentum_probe_v1',{'closure_checks':330,'candidate_closure_residuals':266,'nonzero_right_sides':259,'candidate_threeform_closure_verified':False})
for version,count in (('v1',660),('v2',660),('v3',1980)):
    expect('published_threeform_first_momentum_audit_'+version,{'order_residuals':0,'direct_contraction_residuals':0,'direct_rhs_residuals':0,'direct_contraction_checks':count,'direct_rhs_checks':330,'shape_image_rank':11,'augmented_rank':11})
expect('published_threeform_first_momentum_audit_v3',{'fitted_residuals':0})
expect('threeform_curvature_factor_holdout_v1',{'closure_checks':330,'candidate_closure_residuals':263,'counterfactual_closure_residuals':0,'counterfactual_checks':330,'seed_coordinate':3,'nonzero_right_sides':259,'candidate_threeform_closure_verified':False,'global_polynomial_comparison_verified':False})
value={'passed':True,'schema':'first-momentum-form-inventories-and-normalization-audit-v1','receipt_kind':'Artifact binding for exact GPU witnesses and written analysis, not an automated formal proof checker','new_gpu_validation_stages':28,'finite_form_comparison_inventories_verified':True,'original_threeform_candidate_closure_verified':False,'three_direct_source_terms_verified':True,'bounded_counterfactual_holdout_passed':True,'source_normalization_issue_resolved':False,'global_gauge_witness_constructed':False,'full_published_source_comparison_verified':False,'irreducibility_proved':False,'artifacts':dict(sorted(records.items()))}
output=ROOT/'results/first_momentum_form_normalization_audit_v1/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FORM_NORMALIZATION_AUDIT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
