#!/usr/bin/env python3
"""Twelve grade12 h7 source coordinates, split or formal-dual typed."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GEO=P06/'actual-image-curvature-fourform-grade12-h7-geometric-first-jets.json'
Q2=P06/'actual-image-curvature-fourform-grade12-q2-h7-formal-sources.json'
Q4=P06/'actual-image-curvature-fourform-grade12-q4-h7-filtered-jets.json'
AUX=P06/'actual-image-curvature-fourform-grade16-aux-hook-common-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    geo,q2,q4,aux=[json.loads(p.read_text()) for p in (GEO,Q2,Q4,AUX)]
    assert all(x['passed'] for x in (geo,q2,q4,aux))
    entries=[]
    for e in geo['entries']:
        p=ROOT/e['split_payload'];assert sha(p)==e['split_payload_sha256']
        entries.append({'name':e['name'],'formal_degree':e['formal_degree'],
                        'radical_degree':e['radical_degree'],'height':7,
                        's_order':e['s_order'],'mode':'split','payload':e['split_payload'],
                        'payload_sha256':sha(p),'payload_magic':'P06H12J7'})
    for e in q2['entries']:
        p=ROOT/e['formal_payload'];assert sha(p)==e['formal_payload_sha256']
        entries.append({'name':e['name'],'formal_degree':16,'radical_degree':7,
                        'height':7,'s_order':0,'mode':'formal_dual','payload':e['formal_payload'],
                        'payload_sha256':sha(p),'payload_magic':'P06F14I1'})
    for e in q4['entries']:
        p=ROOT/e['split_payload'];assert sha(p)==e['split_payload_sha256']
        entries.append({'name':e['name'],'formal_degree':12,'radical_degree':5,
                        'height':7,'s_order':1,'mode':'split','payload':e['split_payload'],
                        'payload_sha256':sha(p),'payload_magic':'P06H12J7'})
    for e in aux['entries']:
        if e.get('label')!='20010':continue
        b=next(x for x in e['blocks'] if x['height']==5)
        assert b['N']==3
        p=ROOT/b['split_payload'];assert sha(p)==b['split_payload_sha256']
        entries.append({'name':f"q6-theta24-20010-copy{e['copy']}",
                        'formal_degree':8,'radical_degree':3,'height':7,
                        's_order':2,'mode':'split','payload':b['split_payload'],
                        'payload_sha256':sha(p),'payload_magic':'P06H16J1',
                        'provenance':'explicit s times grade16 q4 h5 block'})
    names=[e['name'] for e in entries]
    expected=['q2-theta16-00010','q4-theta20-00010','q6-theta24-00010',
              'q8-theta28-00010','q2-theta16-00010-extra','q2-theta16-10100',
              'q4-theta20-20010-copy1','q4-theta20-20010-copy2',
              'q4-theta20-20010-copy3','q4-theta20-30100',
              'q6-theta24-20010-copy1','q6-theta24-20010-copy2']
    assert names==expected
    report={'schema':'p06-grade12-h7-twelve-source-manifest-v1','passed':True,
            'entries':entries,'common_parameter':geo['common_parameter'],
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (GEO,Q2,Q4,AUX)},
            'scope':'Complete first/later h7 source-coordinate preflight after lower-height q5 coefficients vanish. Two huge q2 nongeometric columns are formal-dual only; all other ten have exact split payloads. No target, correction, selector or rank inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(x['name'],x['mode']) for x in entries])


if __name__=='__main__':main()
