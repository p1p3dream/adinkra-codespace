#!/usr/bin/env python3
"""Exact CRT reconstruction of the first-lift highest bases."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import (
    read_mod,rational_reconstruct,exact_residual)
from direct_splitting_fourform330_theta12_first_lift_highest_export_v1 import (
    BASE,PRE,TARGET_TYPES,SOURCE_TYPES,build)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('degree',type=int,choices=(13,14))
    parser.add_argument('k',type=int)
    parser.add_argument('label')
    args=parser.parse_args()
    stem=f'theta{args.degree}_first_lift_sparse_k{args.k}_{args.label}_v1'
    export=BASE/f'{stem}.json';matrix=BASE/f'{stem}.bin'
    p1=BASE/f'{stem}_p65519.bin';p2=BASE/f'{stem}_p65521.bin'
    data=json.loads(export.read_text())
    assert data['passed'] and data['binary_sha256']==sha(matrix)
    a,b=read_mod(p1),read_mod(p2)
    assert (a['width'],a['rank'],a['nullity'],a['rows'],a['free'])==(
        b['width'],b['rank'],b['nullity'],b['rows'],b['free'])
    assert (a['width'],a['rows'],a['nullity'])==(
        data['weight_columns'],data['raising_rows'],data['character_nullity'])
    modulus=a['prime']*b['prime'];inverse=pow(a['prime'],-1,b['prime'])
    types=TARGET_TYPES if args.degree==13 else SOURCE_TYPES
    columns,_=build(args.degree,args.k,types[args.label])
    assert len(columns)==a['width']
    basis=[];max_num=max_den=0
    for free,first,second in zip(a['free'],a['vectors'],b['vectors']):
        residues=[x+a['prime']*(((y-x)*inverse)%b['prime'])
                  for x,y in zip(first,second)]
        rational=[rational_reconstruct(x,modulus) for x in residues]
        max_num=max(max_num,*(abs(x.numerator) for x in rational))
        max_den=max(max_den,*(x.denominator for x in rational))
        denominator=math.lcm(*(x.denominator for x in rational))
        integers=[int(x*denominator) for x in rational]
        divisor=math.gcd(*integers)
        integers=[x//divisor for x in integers]
        assert integers[free]>0
        basis.append(integers)
    assert 2*max_num*max_den<modulus
    residual=exact_residual(matrix,basis)
    for i,free in enumerate(a['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(len(basis)) if j!=i)
    encoded=[[[list(radical),list(active),coefficient]
              for (radical,active),coefficient in zip(columns,vector) if coefficient]
             for vector in basis]
    out=BASE/f'theta{args.degree}_first_lift_highest_k{args.k}_{args.label}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-first-lift-highest-crt-v1',
            'passed':True,'degree':args.degree,'radical_degree':args.k,'type':args.label,
            'weight_columns':a['width'],'raising_rows':a['rows'],'rank':a['rank'],
            'multiplicity':len(basis),'basis':encoded,
            'support_sizes':[len(v) for v in encoded],
            'two_primes':[a['prime'],b['prime']],'crt_modulus':modulus,
            'max_reduced_numerator':max_num,'max_reduced_denominator':max_den,
            'exact_raising_residual':residual,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (PRE,export,matrix,p1,p2)},
            'boundary':'Complete exact abstract highest basis for one first-lift sector, not the physical correction image or lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'rank':a['rank'],'nullity':len(basis),
                      'support_max':max(map(len,encoded)),'max_num':max_num,
                      'max_den':max_den}),flush=True)


if __name__=='__main__':main()
