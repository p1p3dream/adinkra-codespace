#!/usr/bin/env python3
"""Seal the fixed-pair restriction and exact reordering survival witnesses."""
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
folder=ROOT/'results/constrained_source_pair_survival_v1'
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
    if not r['passed'] or r['constrained_source_560_witness'] or not r['constrained_source_45_witness'] or [g['nonzero'] for g in r['gates']]!=[0,76,0,126] or r['gates'][1]['witness_num']!=[-400,0] or r['gates'][1]['witness_den']!=539 or r['gates'][1]['witness_tail']!=[11,13,14,16] or r['gates'][3]['witness_num']!=[-60,0] or r['gates'][3]['witness_den']!=539 or r['gates'][3]['witness_tail']!=[14,15,17,24]: raise ValueError('Expected exact fixed-family outcome')
    for suffix,key in (('.json','report_sha256'),('.log','log_sha256'),('.json.bin','payload_sha256')):
        bind(folder/(stage['mode']+suffix),stage[key])
for name in ('docs/constrained-construction-source-pair-survival-contract-20260913.md','docs/constrained-construction-source-pair-survival-proof-20260913.md'):
    bind(ROOT/name)
bind(Path(__file__).resolve())
report={'passed':True,'constrained_source_45_witness':True,'constrained_source_560_witness':True,'direct_45_gpu_witness':True,'560_proof_kind':'Exact four-swap Clifford reordering of the direct45 witness plus the previously sealed r560=r45 Q0 identity; no new numerical560 search','enumerated_560_fixed_family_nonzero':False,'tested_560_fixed_family_tails':26,'tested_45_fixed_family_tails':344,'positive_45_tails':202,'witness_h0':{'tail':[11,13,14,16],'numerator':-400,'denominator':539},'witness_h5':{'tail':[14,15,17,24],'numerator':-60,'denominator':539},'global_constraint_identities_inherited':True,'generic_kernel_membership_exhausted':False,'physical_gauge_descent_proved':False,'susy_join_verified':False,'irreducibility_proved':False,'parent_evidence_binding':'Parent seals are hash-pinned; directly used inputs, proof documents and producers are rehashed. The entire transitive parent artifact tree is not freshly replayed.','artifacts':dict(sorted(records.items()))}
p=folder/'sealed_report.json';p.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(p.read_bytes()).hexdigest()}))
