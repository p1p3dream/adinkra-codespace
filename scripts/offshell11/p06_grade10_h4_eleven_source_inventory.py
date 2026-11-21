#!/usr/bin/env python3
"""Exact eleven-channel first h4 source inventory for grade10."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HEIGHT=P06/'actual-image-curvature-fourform-grade10-h4-candidate-inventory.json'
PRIMITIVE=P06/'actual-image-curvature-fourform-grade10-q4-h4-filtered-jets.json'
G14=P06/'actual-image-curvature-fourform-grade14-first-hook-common-jets.json'
G18=P06/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    height,primitive,g14,g18=[json.loads(p.read_text()) for p in
        (HEIGHT,PRIMITIVE,G14,G18)]
    assert all(x['passed'] for x in (height,primitive,g14,g18))
    assert height['possible_h4_multiplicity_upper_bound']==11
    assert len(primitive['entries'])==6
    entries=[]
    for entry in primitive['entries']:
        assert entry['height']==4 and entry['radical_degree']==4 and entry['split_h4_support']>0
        path=ROOT/entry['split_payload'];assert sha(path)==entry['split_payload_sha256']
        entries.append({'name':entry['name'],'theta_degree':18,'formal_degree':14,
                        'momentum_degree':4,'radical_degree':4,'explicit_s_power':0,
                        'height':4,'split_terms':entry['split_h4_support'],
                        'split_payload':entry['split_payload'],
                        'split_payload_sha256':entry['split_payload_sha256']})
    for old in g14['entries']:
        if not (old['name'].startswith('q4-theta22-20010-copy') or
                old['name']=='q4-theta22-30100'):continue
        assert old['lowest_height']==2
        block=next(b for b in old['blocks'] if b['height']==2)
        assert block['N']==2 and block['s_order']==0 and block['terms']>0
        path=ROOT/block['payload'];assert sha(path)==block['payload_sha256']
        entries.append({'name':'s-'+old['name'].replace('q4','q6',1),
                        'theta_degree':22,'formal_degree':10,'momentum_degree':6,
                        'radical_degree':2,'explicit_s_power':1,'height':4,
                        'split_terms':block['terms'],
                        'split_payload':block['payload'],
                        'split_payload_sha256':block['payload_sha256']})
    old=next(e for e in g18['entries'] if e['label']=='q4-20010')
    block=next(b for b in old['blocks'] if b['height']==0)
    assert block['N']==0 and block['s_order']==0 and block['source_terms']>0
    path=ROOT/block['split_payload'];assert sha(path)==block['split_payload_sha256']
    entries.append({'name':'s2-q8-theta26-20010','theta_degree':26,
                    'formal_degree':6,'momentum_degree':8,
                    'radical_degree':0,'explicit_s_power':2,'height':4,
                    'split_terms':block['source_terms'],
                    'split_payload':block['split_payload'],
                    'split_payload_sha256':block['split_payload_sha256']})
    assert len(entries)==11 and len(set(e['name'] for e in entries))==11
    assert [sum(e['radical_degree']==n for e in entries) for n in (4,2,0)]==[6,4,1]
    report={
        'schema':'p06-grade10-h4-eleven-source-inventory-v1','passed':True,
        'complete_abstract_source_dimension':38,
        'prior_h0_h2_necessary_killed_coefficients':5,
        'exact_actual_first_h4_source_multiplicity':11,
        'entries':entries,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HEIGHT,PRIMITIVE,G14,G18)},
        'scope':'Exact first h4 source-jet inventory after prior h0/h2 necessary coefficient exclusions. No grade10 C_sigma kernel, Fhat target rank, h3 correction or selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(entries))


if __name__=='__main__':main()
