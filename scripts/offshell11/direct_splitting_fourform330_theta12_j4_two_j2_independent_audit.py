#!/usr/bin/env python3
"""Independent exact j4 residual for two displayed j2-scalar necessary lifts."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j4_two_j2_witnesses_independent_audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()
def q(x):return Fraction(x[0],x[1])

def main():
    prod_path=BASE/'theta12_j4_two_j2_witnesses.json'
    lead_path=BASE/'theta10_j2_lift_scalar.json'
    target_audit=BASE/'theta11_j4_target_independent_audit.json'
    prod,leading,target=[json.loads(p.read_text()) for p in (prod_path,lead_path,target_audit)]
    assert all(x['passed'] for x in (prod,leading,target))
    paths=[prod_path,lead_path,target_audit]
    outputs={}
    for typ,dim in (('16',72),('128',106)):
        mpath=BASE/f'theta10_momentum_pullback_k4_84n_j4_{typ}.json'
        dpath=BASE/f'theta12_adjoint_k4_84n_j4_{typ}.json'
        momentum,correction=[json.loads(p.read_text()) for p in (mpath,dpath)]
        paths.extend((mpath,dpath))
        assert len(momentum['copies'])==len(correction['copies'])==32
        sector=[]
        for witness in leading['independent_j2_witnesses']:
            v=[[Fraction(0),Fraction(0)] for _ in range(dim)]
            for name,receipt_key in (('leading_source_support','projected_momentum_values_rational_pairs'),
                                     ('correction_support','projected_d0_values_rational_pairs')):
                data=momentum if name=='leading_source_support' else correction
                for label,coeff in witness[name]:
                    if label[0]!=4:continue
                    assert label[1:3]==['84','84n']
                    for r,pair in enumerate(data[receipt_key][label[3]]):
                        v[r][0]+=q(coeff)*q(pair[0])
                        v[r][1]+=q(coeff)*q(pair[1])
            sector.append(v)
        expected=prod['sectors'][typ]['outputs']
        assert [[[[x.numerator,x.denominator] for x in pair] for pair in vec]
                for vec in sector]==expected
        outputs[typ]=sector
    flat=[]
    for typ in ('16','128'):
        for i in range(len(outputs[typ][0])):
            for component in range(2):
                flat.append([outputs[typ][w][i][component] for w in (0,1)])
    assert len(flat)==356
    minor=flat[0][0]*flat[2][1]-flat[0][1]*flat[2][0]
    assert [0,2,[minor.numerator,minor.denominator]]==prod['rank_two_minor']
    assert minor==Fraction(149076046260399922647650921447424,2825555119432818869)
    assert [sum(any(x) for x in v) for v in outputs['16']]==[36,36]
    assert all(not any(x) for v in outputs['128'] for x in v)
    receipt={'schema':'direct-splitting-fourform330-theta12-j4-two-j2-independent-audit-v1',
             'passed':True,'target_complex_rows':178,'type16_nonzero_rows':[36,36],
             'type128_all_zero':True,'rank_two_minor':[minor.numerator,minor.denominator],
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Exact two displayed j2-scalar source/correction pairs on complete j4 invariant target, from independently bound target ABI and per-sector adjoints. Both displayed corrections spill independently. Alternative lower corrections and k5 correction remain open; no full first-lift obstruction.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),minor)

if __name__=='__main__':main()
