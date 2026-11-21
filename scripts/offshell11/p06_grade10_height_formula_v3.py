#!/usr/bin/env python3
"""All-38 corrected grade10 generic height bounds with explicit s constraint."""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HOM=P06/'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
LOW=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
H4=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
OUT=P06/'actual-image-curvature-fourform-grade10-height-formula-v3.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    hom,low,h4=[json.loads(p.read_text()) for p in (HOM,LOW,H4)]
    assert all(x['passed'] for x in (hom,low,h4))
    assert hom['source_dimension']==38
    rows=[];counts=Counter()
    for row in hom['complete_irrep_rows']:
        q,s,theta=(row[k] for k in ('momentum_degree','s_power','theta'))
        d=32-theta
        options=[]
        for N in range(17):
            numerator=q-1+N-d//2
            if numerator<0 or numerator%2:continue
            order=numerator//2
            if order<s:continue
            options.append((N+2*order,N,order))
        assert options
        h,N,order=min(options)
        counts[h]+=row['hom_multiplicity']
        rows.append({'theta':theta,'q':q,'s_power':s,'irrep':row['irrep'],
                     'multiplicity':row['hom_multiplicity'],
                     'corrected_generic_first_height':h,
                     'first_allowed_radical_degree':N,
                     'first_allowed_s_order':order,
                     'old_reported_lower_bound':row['first_height_lower_bound']})
    assert sum(counts.values())==38
    assert [counts[h] for h in (0,2,4,6)]==[1,4,11,7]
    assert low['actual_h0_multiplicity']==1 and low['actual_h2_multiplicity']==4
    assert h4['exact_actual_first_h4_source_multiplicity']==11
    report={
        'schema':'p06-grade10-height-formula-v3','passed':True,
        'source_dimension':38,
        'corrected_formula':'For formal d=32-theta, enumerate 0<=N<=16 with integer ord_s=(q-1+N-d/2)/2 >= explicit s_power; h=N+2ord_s. Do not add 2s after minimization.',
        'rows':rows,
        'multiplicity_by_corrected_generic_first_height':dict(sorted(counts.items())),
        'typed_actual_multiplicity_h0_h2_h4':[1,4,11],
        'h6_possible_source_multiplicity_upper_bound':7,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HOM,LOW,H4)},
        'scope':'Exact generic regular valuation lower bounds for all38 abstract grade10 channels, with typed actual first jets through h4. Seven h6 candidates still require primitive source typing. No C_sigma, Fhat or selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),dict(sorted(counts.items())))


if __name__=='__main__':main()
