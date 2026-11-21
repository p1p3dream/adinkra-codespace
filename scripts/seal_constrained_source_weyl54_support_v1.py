#!/usr/bin/env python3
"""Seal the exact primitive split and bounded degree13 zero."""
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
folder=ROOT/'results/constrained_source_weyl54_support_v1'
records={}
def bind(p,expected=None):
    with p.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
    if expected is not None and digest!=expected: raise ValueError('Hash mismatch: '+str(p))
    name=str(p.relative_to(ROOT))
    if name in records and records[name]!=digest: raise ValueError('Conflicting hash')
    records[name]=digest
    return digest
value=json.loads((folder/'validation_report.json').read_text())
if not value['passed'] or [s['mode'] for s in value['stages']]!=['memcheck','synccheck','normal','replay']: raise ValueError('Missing four-mode validation')
bind(folder/'validation_report.json')
parents={}
for name,expected in value['parent_seals'].items():
    p=ROOT/'results'/name/'sealed_report.json'
    bind(p,expected)
    prior=json.loads(p.read_text())
    if not prior['passed']: raise ValueError('Failed prior')
    pa=prior['artifacts']
    if isinstance(pa,list): pa={a['path']:a['sha256'] for a in prior.get('inputs',[])+pa}
    for filename,digest in pa.items():
        if filename in parents and parents[filename]!=digest: raise ValueError('Conflicting parent artifact')
        parents[filename]=digest
for name,digest in value['source_and_binary_hashes'].items():
    bind(ROOT/name,digest)
    if name in parents and parents[name]!=digest: raise ValueError('Direct dependency differs from parent: '+name)
for stage in value['stages']:
    r=stage['result']
    if not r['passed'] or not r['two_inequivalent_multiplicity_supports'] or [t['absolute_output_charge'] for t in r['tests']] != [6,4] or [t['raw_H0_value'] for t in r['tests']] != [-84480,-42240] or r['h0_norm']!=1432569600 or r['physical_gauge_kernel_established']: raise ValueError('Expected exact support and scope')
    for suffix,key in (('.json','report_sha256'),('.log','log_sha256'),('.json.bin','payload_sha256')):
        bind(folder/(stage['mode']+suffix),stage[key])
for name in ('docs/constrained-construction-weyl54-support-contract-20260913.md','docs/constrained-construction-weyl54-support-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
report={'passed':True,'actual_source_restriction_checked':True,'normalized_inverse_dual_clifford_row_checked':True,'two_inequivalent_multiplicity_supports':True,'generic_simple_for_this_extraction':False,'full_generic_quotient_rank_computed':False,'physical_gauge_kernel_established':False,'local_indecomposability_decided':False,'irreducibility_proved':False,'parent_evidence_binding':'Parent seals are hash-pinned; directly used inputs, proof documents and producers are rehashed. The entire transitive parent artifact tree is not freshly replayed.','artifacts':dict(sorted(records.items()))}
p=folder/'sealed_report.json';p.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(p.read_bytes()).hexdigest()}))
