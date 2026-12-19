#!/usr/bin/env python3
"""Seven first-h5 grade12 source jets with exact s-dressed provenance."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
Q3=P06/'actual-image-curvature-fourform-grade12-q3-h5-filtered-jets.json'
G16_Q3=P06/'actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json'
G16_AUX=P06/'actual-image-curvature-fourform-grade16-aux-hook-common-jets.json'
REUSE=P06/'actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    q3=json.loads(Q3.read_text());g16=json.loads(G16_Q3.read_text())
    aux=json.loads(G16_AUX.read_text());reuse=json.loads(REUSE.read_text())
    assert all(x['passed'] for x in (q3,g16,aux,reuse))
    entries=[]
    for e in q3['entries']:
        assert e['height']==5 and e['radical_degree']==5 and e['formal_degree']==14
        entries.append({'name':e['name'],'formal_degree':14,'radical_degree':5,
                        'height':5,'s_order':0,'split_payload':e['split_payload'],
                        'split_payload_sha256':e['split_payload_sha256'],
                        'split_support':e['split_h5_support'],'payload_magic':'P06H12J5'})
    for r in g16['rows']:
        if r.get('q')!=3 or r.get('label') not in ('q3-20100-copy1','q3-20100-copy3'):continue
        b=next(x for x in r['blocks'] if x['height']==3)
        p=ROOT/b['payload'];assert sha(p)==b['payload_sha256']
        entries.append({'name':f"q5-theta22-20100-{r['label'].split('-')[-1]}",
                        'formal_degree':10,'radical_degree':3,'height':5,'s_order':1,
                        'split_payload':b['payload'],'split_payload_sha256':sha(p),
                        'split_support':b['terms'],'payload_magic':'P06H16J1',
                        'provenance':'explicit s times grade16 q3 first h3'})
    for r in aux['entries']:
        if r.get('label')!='20100':continue
        b=next(x for x in r['blocks'] if x['height']==3)
        p=ROOT/b['split_payload'];assert sha(p)==b['split_payload_sha256']
        entries.append({'name':f"q7-theta26-20100-copy{r['copy']}",
                        'formal_degree':6,'radical_degree':1,'height':5,'s_order':2,
                        'split_payload':b['split_payload'],'split_payload_sha256':sha(p),
                        'split_support':b['source_terms'],'payload_magic':'P06H16J1',
                        'provenance':'explicit s times grade16 q5 first h3; grade16 source already carries one s in Koszul primitive degree'})
    expected=['q3-theta18-10010',*[f'q3-theta18-20100-copy{i}' for i in (1,2,3)],
              'q5-theta22-20100-copy1','q5-theta22-20100-copy3','q7-theta26-20100-copy1']
    assert [e['name'] for e in entries]==expected
    assert len(entries)==7
    report={'schema':'p06-grade12-h5-seven-source-manifest-v1','passed':True,
            'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
            'entries':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Q3,G16_Q3,G16_AUX,REUSE)},
            'scope':'Seven first-h5 sources after lower q5 h1 elimination. This inventory does not include later jets of surviving h3 sources at h7, or test Fhat, corrections or selector.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(x['name'],x['split_support']) for x in entries])


if __name__=='__main__':main()
