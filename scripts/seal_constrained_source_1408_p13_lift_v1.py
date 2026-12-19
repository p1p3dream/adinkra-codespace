#!/usr/bin/env python3
"""Seal the exact primitive split and bounded degree13 zero."""
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
folder=ROOT/'results/constrained_source_1408_p13_lift_v1'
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
    for filename,digest in prior['artifacts'].items():
        if filename in parents and parents[filename]!=digest: raise ValueError('Conflicting parent artifact')
        parents[filename]=digest
for name,digest in value['source_and_binary_hashes'].items():
    bind(ROOT/name,digest)
    if name in parents and parents[name]!=digest: raise ValueError('Direct dependency differs from parent: '+name)
for stage in value['stages']:
    r=stage['result']
    if not r['passed'] or any(t['invariant_pair'] != [0,0] for t in r['tests']) or [t['degree'] for t in r['tests']] != [17,19] or r['tests'][0]['changed_dot'] != [-230400,0] or r['tests'][1]['changed_dot'] != [0,614400]: raise ValueError('Expected bounded upper pair zero')
    for suffix,key in (('.json','report_sha256'),('.log','log_sha256'),('.json.bin','payload_sha256')):
        bind(folder/(stage['mode']+suffix),stage[key])
for name in ('docs/constrained-construction-source-1408-p13-lift-contract-20260913.md','docs/constrained-construction-source-1408-p13-lift-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
report={'passed':True,'literal_lifts_and_full_lambda_recurrence_checked':True,'degree17_degree19_pairings_checked':True,'bounded_degree17_degree19_zero_on_fixed_witness':True,'all_weighted_extractions_excluded':False,'physical1408_normalization_joined':False,'equals_existing560_row_on_source':False,'gauge_quotient_constructed':False,'irreducibility_proved':False,'parent_evidence_binding':'Parent seals are hash-pinned; directly used inputs, proof documents and producers are rehashed. The entire transitive parent artifact tree is not freshly replayed.','artifacts':dict(sorted(records.items()))}
p=folder/'sealed_report.json';p.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(p.read_bytes()).hexdigest()}))
