#!/usr/bin/env python3
"""Exact Spin9 scalar-source multiplicities through theta degree eight."""
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/higher_character.json'
TARGETS={'36':(2,2,0,0),'84':(2,2,2,0),'126':(2,2,2,2)}


def character_weights():
    weights=list(itertools.product((-1,1),repeat=4))*2
    table=[{(0,0,0,0):1}]+[{} for _ in range(8)]
    for weight in weights:
        for degree in range(8,0,-1):
            for old,count in list(table[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                table[degree][new]=table[degree].get(new,0)+count
    return table


def weyl_signed_rho():
    rho=(7,5,3,1)
    result=[]
    for permutation in itertools.permutations(range(4)):
        inversions=sum(permutation[i]>permutation[j]
                       for i in range(4) for j in range(i+1,4))
        for signs in itertools.product((-1,1),repeat=4):
            determinant=(-1 if inversions&1 else 1)
            for sign in signs:determinant*=sign
            result.append((tuple(signs[i]*rho[permutation[i]] for i in range(4)),
                           determinant))
    if len(result)!=384:raise AssertionError('B4 Weyl order')
    return rho,result


def multiplicity(weights,rho,weyl,highest):
    return sum(determinant*weights.get(
        tuple(highest[i]+rho[i]-shifted[i] for i in range(4)),0)
        for shifted,determinant in weyl)


def main():
    weights=character_weights();rho,weyl=weyl_signed_rho()
    counts={str(degree):{label:multiplicity(weights[degree],rho,weyl,highest)
                         for label,highest in TARGETS.items()}
            for degree in (0,2,4,6,8)}
    if counts['0']!={'36':0,'84':0,'126':0}:raise AssertionError('theta0')
    if counts['2']!={'36':3,'84':3,'126':1}:raise AssertionError('theta2')
    if counts['4']!={'36':6,'84':7,'126':10}:raise AssertionError('theta4')
    if counts['6']!={'36':24,'84':28,'126':25}:raise AssertionError('theta6')
    if counts['8']!={'36':49,'84':73,'126':85}:raise AssertionError('theta8')
    report={'schema':'direct-splitting-fourform330-320-higher-character-v1',
            'passed':True,'multiplicities':counts,
            'scalar_channel_counts':{key:row['36']+2*row['84']+row['126']
                                     for key,row in counts.items()},
            'weight_support_sizes':{str(degree):len(weights[degree])
                                    for degree in (0,2,4,6,8)},
            'weyl_group_order':len(weyl),
            'boundary':'Character inventory only. Physical scalar source counts at theta6 and theta8 are 105 and 280. Character counts do not establish a P320 kernel, a regularity bound, C_sigma or Fhat image.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    digest=hashlib.sha256(OUT.read_bytes()).hexdigest()
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':digest,
                      'counts':report['scalar_channel_counts']}))


if __name__=='__main__':main()
