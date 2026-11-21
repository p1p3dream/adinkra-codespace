#!/usr/bin/env python3
"""CRT and physical certificate for the theta10 j2 scalar target."""
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import (
    read_mod,rational_reconstruct,exact_residual)
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_theta12_first_lift_highest_export_v1 import build
from direct_splitting_fourform330_d1_320_theta4_scalar_target_basis import lie_residual
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPORT=BASE/'theta12_scalar_target_theta10_j2_sparse_v1.json'
MATRIX=BASE/'theta12_scalar_target_theta10_j2_sparse_v1.bin'
OUT=BASE/'theta12_scalar_target_theta10_j2_basis_v1.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    export=json.loads(EXPORT.read_text())
    assert export['passed'] and export['binary_sha256']==sha(MATRIX)
    p1=BASE/'theta12_scalar_target_theta10_j2_sparse_v1_p65519.bin'
    p2=BASE/'theta12_scalar_target_theta10_j2_sparse_v1_p65521.bin'
    a,b=read_mod(p1),read_mod(p2)
    assert (a['width'],a['rank'],a['nullity'],a['rows'],a['free'])==(
        b['width'],b['rank'],b['nullity'],b['rows'],b['free'])
    assert (a['width'],a['rank'],a['nullity'],a['rows'])==(13872,13871,1,34492)
    modulus=a['prime']*b['prime'];inverse=pow(a['prime'],-1,b['prime'])
    residues=[x+a['prime']*(((y-x)*inverse)%b['prime'])
              for x,y in zip(a['vectors'][0],b['vectors'][0])]
    rational=[rational_reconstruct(x,modulus) for x in residues]
    max_num=max(abs(x.numerator) for x in rational)
    max_den=max(x.denominator for x in rational)
    assert 2*max_num*max_den<modulus
    denominator=math.lcm(*(x.denominator for x in rational))
    integers=[int(x*denominator) for x in rational]
    divisor=math.gcd(*integers);integers=[x//divisor for x in integers]
    assert integers[a['free'][0]]>0
    residual=exact_residual(MATRIX,[integers])
    columns,_=build(10,2,(0,0,0,0))
    abstract=[[[*radical],[*active],coefficient]
              for (radical,active),coefficient in zip(columns,integers) if coefficient]
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    physical=defaultdict(complex)
    for radical,active,coefficient in abstract:
        parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
        labels=[i for i,_ in parts]
        orientation=sign(labels);assert orientation
        value=complex(coefficient*orientation)
        for _,factor in parts:value*=complex(*factor)
        mask=sum(1<<i for i in labels)
        assert mask.bit_count()==10 and (mask&65535).bit_count()==2
        physical[mask]+=value
    physical={mask:image.gaussian(value) for mask,value in physical.items() if value}
    lie={f'{i},{j}':lie_residual({mask:complex(*value) for mask,value in physical.items()},h,i,j)
         for i,j in itertools.combinations(range(9),2)}
    assert not any(lie.values())
    pivot=min(physical)
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j2-basis-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':2,
            'invariant_dimension':1,'weight_columns':a['width'],'raising_rows':a['rows'],
            'rank':a['rank'],'two_primes':[a['prime'],b['prime']],
            'max_reduced_numerator':max_num,'max_reduced_denominator':max_den,
            'exact_raising_residual':residual,'all36_lie_residuals':lie,
            'abstract_basis_support':len(abstract),'physical_basis_support':len(physical),
            'coordinate_mask':pivot,'coordinate_value':list(physical[pivot]),
            'abstract_basis':abstract,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (EXPORT,MATRIX,p1,p2,PHASE)},
            'boundary':'Complete invariant j2 scalar target and physical detecting pivot. Source L330 response, symbol and first lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'abstract_support':len(abstract),'physical_support':len(physical),
                      'pivot':[pivot,*physical[pivot]],'max_num':max_num,'max_den':max_den}))


if __name__=='__main__':main()
