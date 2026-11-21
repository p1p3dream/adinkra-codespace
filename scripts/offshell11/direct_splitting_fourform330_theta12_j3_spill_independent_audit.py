#!/usr/bin/env python3
"""Independent all-row j3 residual for the displayed theta10/theta12 pair."""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j3_42term_spill_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(pair[0],pair[1])

def main():
    producer_path=BASE/'theta12_j3_42term_spill.json'
    lead_path=BASE/'theta10_scalar_j01_rowspace.json'
    corr_path=BASE/'theta12_j012_42term_correction_solution.json'
    producer,lead,corr=[json.loads(p.read_text()) for p in (producer_path,lead_path,corr_path)]
    leading={tuple(lead['source_labels'][i]):Fraction(n,d)
             for i,n,d in lead['scalar_j1_normalized_kernel_witness']['support']}
    correction={tuple(label):q(pair) for label,pair in corr['correction_support']}
    assert len(leading)==42 and len(correction)==29
    hashes={str(p.relative_to(ROOT)):sha(p) for p in (producer_path,lead_path,corr_path)}
    result={}
    for typ,dim in (('16',48),('128',68)):
        vector=[[Fraction(0),Fraction(0)] for _ in range(dim)]
        for (k,label,branch,copy),coef in leading.items():
            if k!=3:continue
            path=BASE/f'theta10_momentum_pullback_k3_{branch}_j3_{typ}.json'
            data=json.loads(path.read_text());hashes[str(path.relative_to(ROOT))]=sha(path)
            for i,(re,im) in enumerate(data['projected_momentum_values_rational_pairs'][copy]):
                vector[i][0]+=coef*q(re)
                vector[i][1]+=coef*q(im)
        for (k,label,branch,copy),coef in correction.items():
            if k!=3:continue
            path=BASE/f'theta12_adjoint_k3_{branch}_j3_{typ}.json'
            data=json.loads(path.read_text());hashes[str(path.relative_to(ROOT))]=sha(path)
            for i,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                vector[i][0]+=coef*q(re)
                vector[i][1]+=coef*q(im)
        assert len(vector)==dim
        assert [[[x.numerator,x.denominator] for x in row] for row in vector]==producer['sectors'][typ]['all_rows']
        nonzero=[[i,[[x.numerator,x.denominator] for x in row]]
                 for i,row in enumerate(vector) if any(row)]
        assert nonzero==producer['sectors'][typ]['nonzero_rows']
        result[typ]={'dimension':dim,'nonzero':len(nonzero),'first_nonzero':nonzero[0] if nonzero else None}
    assert result['16']['nonzero']==24 and result['128']['nonzero']==0
    receipt={'schema':'direct-splitting-fourform330-theta12-j3-spill-independent-audit-v1',
             'passed':True,'sectors':result,'input_sha256':hashes,
             'scope':'All116 complex j3 target rows independently contracted from 42-term theta10 leading and 29-term theta12 correction adjoint receipts. Displayed correction has nonzero spill in type16, but k4 sources or alternative k3 correction may repair it. No first-lift obstruction.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),result)

if __name__=='__main__':main()
