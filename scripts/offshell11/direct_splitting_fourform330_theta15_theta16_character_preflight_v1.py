#!/usr/bin/env python3
"""Exact Spin(9) character inventory for the second momentum-order lift."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as prior

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta15_theta16_character_preflight_v1.json'
FIRST=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(left,right):
    out=defaultdict(int)
    for a,ca in left.items():
        for b,cb in right.items():
            out[tuple(a[i]+b[i] for i in range(4))]+=ca*cb
    return out


def main():
    weights=list(itertools.product((-1,1),repeat=4))
    half=[{(0,0,0,0):1}]+[{} for _ in range(16)]
    for weight in weights:
        for degree in range(16,0,-1):
            for old,count in list(half[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                half[degree][new]=half[degree].get(new,0)+count
    rho,weyl=prior.weyl_signed_rho()
    assert len(weyl)==384
    def graded(degree,kind):
        rows=[]
        for k in range(degree+1):
            if k>16 or degree-k>16:
                rows.append({'radical_degree':k,'total':0});continue
            character=convolution(half[k],half[degree-k])
            if kind=='target':
                counts={'16':prior.multiplicity(character,rho,weyl,(1,1,1,1)),
                        '128':prior.multiplicity(character,rho,weyl,(3,1,1,1))}
                total=4*counts['16']+2*counts['128']
            else:
                counts={name:prior.multiplicity(character,rho,weyl,weight)
                        for name,weight in prior.TARGETS.items()}
                total=counts['36']+2*counts['84']+counts['126']
            rows.append({'radical_degree':k,**counts,'total':total})
        return rows
    target=graded(15,'target')
    correction=graded(16,'source')
    first=json.loads(FIRST.read_text())
    assert first['passed']
    report={'schema':'direct-splitting-fourform330-theta15-theta16-character-preflight-v1',
            'passed':True,'theta15_second_lift_target':target,
            'theta16_second_correction_source':correction,
            'total_target_complex':sum(x['total'] for x in target),
            'total_correction_complex':sum(x['total'] for x in correction),
            'first_correction_support_through_grade_eight':True,
            'target_grades_reachable_from_first_correction':list(range(9)),
            'spin9_weyl_order':len(weyl),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (prior.OUT,FIRST,Path(__file__))},
            'boundary':'Character inventory and degree-support estimate only. No second-order defect, target pairing, correction image or extension witness.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'total_target_complex':report['total_target_complex'],
                      'total_correction_complex':report['total_correction_complex'],
                      'target_grades_0_to_8':[x['total'] for x in target[:9]]}))


if __name__=='__main__':main()
