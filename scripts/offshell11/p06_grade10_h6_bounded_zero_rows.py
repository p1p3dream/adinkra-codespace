#!/usr/bin/env python3
"""Bind finite h6 primitive zero-row preflight without a global inference."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
ROWS=[(54817,26898),(5864,27070),(27031,5739),(6169,5739),
      (46241,27058),(0,296),(65149,0),
      (32381,1),(48765,2),(64573,576),(56953,8196),
      (5737,10263),(59413,5736)]
SOURCE=P06/'actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json'
SOURCE_AUDIT=P06/'actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json'
NONZERO=P06/'actual-image-curvature-fourform-grade10-q3-theta16-h6-nonzero-independent-audit-v1.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h6-primitive-bounded-zero-rows.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    bound=[SOURCE,SOURCE_AUDIT,NONZERO]
    assert all(json.loads(p.read_text())['passed'] for p in bound)
    data=[]
    for a,b in ROWS:
        p=(P06/'actual-image-curvature-fourform-grade10-h6-primitive-one-row-preflight.json'
           if (a,b)==ROWS[0] else
           P06/f'actual-image-curvature-fourform-grade10-h6-primitive-row-{a}-{b}-preflight.json')
        x=json.loads(p.read_text())
        assert x['passed'] and (x['input'],x['output'])==(a,b)
        assert len(x['entries'])==4 and all(e['raw_target_value']==0 for e in x['entries'])
        assert x['dual_formal_support']>0 and x['dual_split_support']>0
        bound.append(p)
        data.append({'input':a,'output':b,'four_primitive_raw_values':[0]*4,
                     'dual_formal_support':x['dual_formal_support'],
                     'dual_split_support':x['dual_split_support']})
    report={'schema':'p06-grade10-h6-primitive-bounded-zero-rows-v1','passed':True,
            'rows':data,'count':len(data),
            'nonzero_actual_source_jet_certified_separately':True,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in bound},
            'scope':'Thirteen nontrivial finite raw target rows vanish on four primitive h6 q3 channels. The actual split source is nonzero. The three s-dressed h6 channels, complete target map, C_sigma and h5 correction remain open; no global zero or selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
