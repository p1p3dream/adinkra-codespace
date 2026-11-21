#!/usr/bin/env python3
"""Exact radical-graded character and support preflight for the theta-eight lift."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter,defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as character
import direct_splitting_fourform330_d1_320_theta7_residual as residual

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta8_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(first,second):
    out=defaultdict(int)
    for a,na in first.items():
        for b,nb in second.items():
            out[tuple(a[i]+b[i] for i in range(4))]+=na*nb
    return out


def main():
    weights=list(itertools.product((-1,1),repeat=4))
    one=[{(0,0,0,0):1}]+[{} for _ in range(8)]
    for weight in weights:
        for degree in range(8,0,-1):
            for old,count in list(one[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                one[degree][new]=one[degree].get(new,0)+count
    rho,weyl=character.weyl_signed_rho()
    source=[]
    for k in range(9):
        product=convolution(one[k],one[8-k])
        row={name:character.multiplicity(product,rho,weyl,highest)
             for name,highest in character.TARGETS.items()}
        row['physical_total']=row['36']+2*row['84']+row['126']
        source.append(row)
    target=[]
    for k in range(8):
        product=convolution(one[k],one[7-k])
        m16=character.multiplicity(product,rho,weyl,(1,1,1,1))
        m128=character.multiplicity(product,rho,weyl,(3,1,1,1))
        target.append({'16':m16,'128':m128,'W320_singlets':4*m16+2*m128})
    if sum(row['physical_total'] for row in source)!=280:
        raise AssertionError('theta8 source character')
    if sum(row['W320_singlets'] for row in target)!=260:
        raise AssertionError('theta7 target character')
    with gzip.open(residual.PAYLOAD,'rt') as handle:records=json.load(handle)['rows']
    support=Counter((mask&65535).bit_count() for _,_,mask,_,_ in records)
    if sum(support.values())!=721136 or set(support)!={2,3,4}:
        raise AssertionError('residual radical support')
    possible=[k for k in range(9) if k in support or k-1 in support]
    if possible!=[2,3,4,5]:raise AssertionError('necessary source grades')
    report={'schema':'direct-splitting-fourform330-320-theta8-preflight-v1',
            'passed':True,'theta8_source_by_radical_degree':source,
            'theta7_W320_target_by_radical_degree':target,
            'theta7_residual_radical_support':dict(sorted(support.items())),
            'necessary_source_radical_degrees':possible,
            'necessary_source_channel_count':sum(source[k]['physical_total']
                                                 for k in possible),
            'total_source_channels':280,'total_target_singlets':260,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (character.OUT,residual.OUT,residual.PAYLOAD)},
            'boundary':'Character and support only. Ordinary theta derivative can map source radical degree k to target degree k or k−1, so a correction of a residual supported at degrees2,3,4 needs only source degrees2..5 as a necessary screen. No theta8 operator image, C_sigma or Fhat result.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'necessary_channels':report['necessary_source_channel_count'],
                      'residual_support':report['theta7_residual_radical_support']}))


if __name__=='__main__':main()
