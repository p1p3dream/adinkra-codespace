#!/usr/bin/env python3
"""Independent full38 generic-height formula and typed low-jet crosscheck."""
from __future__ import annotations

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()

def main():
    prod_path=P06/'actual-image-curvature-fourform-grade10-height-formula-v3.json'
    hom_path=P06/'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
    h0h2_path=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
    h4_path=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
    paths=[prod_path,hom_path,h0h2_path,h4_path]
    prod,hom,low,h4=[json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (prod,hom,low,h4))
    rows=[];counts=Counter()
    for item in hom['complete_irrep_rows']:
        q=item['momentum_degree'];s=item['s_power'];theta=item['theta']
        d=32-theta
        choices=[]
        for radical in range(max(0,d-16),min(d,16)+1):
            raw=q-1+radical-d//2
            if raw%2:continue
            order=raw//2
            if order<s:continue
            choices.append((radical+2*order,radical,order))
        assert choices
        height,radical,order=min(choices)
        rows.append({'theta':theta,'q':q,'irrep':item['irrep'],'s_power':s,
                     'multiplicity':item['hom_multiplicity'],
                     'corrected_generic_first_height':height,
                     'first_allowed_radical_degree':radical,
                     'first_allowed_s_order':order})
        counts[height]+=item['hom_multiplicity']
    assert sum(counts.values())==hom['source_dimension']==prod['source_dimension']==38
    assert dict(sorted(counts.items()))=={0:1,2:4,4:11,6:7,8:9,10:6}
    for key,expected in zip(rows,prod['rows']):
        assert all(key[k]==expected[k] for k in key)
    assert low['actual_h0_multiplicity']==1 and low['actual_h2_multiplicity']==4
    assert h4['exact_actual_first_h4_source_multiplicity']==11
    typed={(e['theta_degree'],e['momentum_degree']) for e in h4['entries']}
    assert typed=={(18,4),(22,6),(26,8)}
    receipt={'schema':'p06-grade10-height-formula-v3-independent-audit-v1',
             'passed':True,'source_rows':len(rows),'source_dimension':38,
             'generic_height_multiplicities':{str(k):v for k,v in sorted(counts.items())},
             'typed_actual_low_heights':{'0':1,'2':4,'4':11},
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Independent all38 generic first-height enumeration with integer ord_s >= explicit dressing, and equality of typed h0/h2/h4 counts. h6+ are upper-bound candidates until actual jets are typed; no selector claim.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),dict(sorted(counts.items())))

if __name__=='__main__':main()
