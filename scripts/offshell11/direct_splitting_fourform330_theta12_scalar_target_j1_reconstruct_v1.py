#!/usr/bin/env python3
"""CRT and direct physical certificate for the theta10 j1 scalar target."""
import hashlib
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
from direct_splitting_fourform330_theta12_scalar_target_j1_export_v1 import (
    BASE,OUT as EXPORT,MATRIX,columns_at_weight,sha)
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'
MODS=(BASE/'theta12_scalar_target_theta10_j1_sparse_v1_p65519.bin',
      BASE/'theta12_scalar_target_theta10_j1_sparse_v1_p65521.bin')
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def main():
    export=json.loads(EXPORT.read_text())
    if not export['passed'] or export['binary_sha256']!=sha(MATRIX):
        raise AssertionError('sparse matrix binding')
    first,second=[read_mod(path) for path in MODS]
    if (first['width'],first['rank'],first['nullity'],first['rows'],first['free']) != (
            second['width'],second['rank'],second['nullity'],second['rows'],second['free']):
        raise AssertionError('two-prime pivot mismatch')
    if (first['width'],first['rank'],first['nullity'],first['rows']) != (2208,2207,1,5132):
        raise AssertionError('target kernel dimensions')
    modulus=first['prime']*second['prime']
    inverse=pow(first['prime'],-1,second['prime'])
    residues=[a+first['prime']*(((b-a)*inverse)%second['prime'])
              for a,b in zip(first['vectors'][0],second['vectors'][0])]
    rational=[rational_reconstruct(value,modulus) for value in residues]
    max_num=max(abs(value.numerator) for value in rational)
    max_den=max(value.denominator for value in rational)
    if 2*max_num*max_den>=modulus:
        raise AssertionError('CRT uniqueness bound')
    common=math.lcm(*(value.denominator for value in rational))
    integers=[int(value*common) for value in rational]
    divisor=math.gcd(*integers)
    integers=[value//divisor for value in integers]
    if integers[first['free'][0]]<=0:
        raise AssertionError('primitive free sign')
    exact=exact_residual(MATRIX,[integers])
    columns=columns_at_weight()
    seed=[[[*radical],[*active],coefficient]
          for (radical,active),coefficient in zip(columns,integers) if coefficient]
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    maps=image.spinor_maps(g,c,phase,cd.charge_dual())
    physical=defaultdict(complex)
    for radical,active,coefficient in seed:
        pieces=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
        labels=[i for i,_ in pieces]
        orientation=sign(labels)
        if not orientation:raise AssertionError('spinor collision')
        value=complex(coefficient*orientation)
        for _,factor in pieces:value*=complex(*factor)
        mask=sum(1<<i for i in labels)
        if mask.bit_count()!=10 or (mask&65535).bit_count()!=1:
            raise AssertionError('physical target degree')
        physical[mask]+=value
    physical={mask:image.gaussian(value) for mask,value in physical.items() if value}
    pivot=min(physical)
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j1-basis-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':1,
            'invariant_dimension':1,'weight_columns':2208,'raising_rows':5132,
            'rank':2207,'two_primes':[first['prime'],second['prime']],
            'crt_modulus':modulus,'max_reduced_numerator':max_num,
            'max_reduced_denominator':max_den,
            'exact_raising_residual':exact,
            'abstract_basis_support':len(seed),'abstract_basis':seed,
            'physical_basis_support':len(physical),
            'physical_basis':[[mask,*pair] for mask,pair in sorted(physical.items())],
            'coordinate_mask':pivot,'coordinate_value':list(physical[pivot]),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (EXPORT,MATRIX,*MODS,PHASE,cd.GAMMA,cd.SCREEN)},
            'boundary':'Complete invariant theta10 j1 scalar target and detecting physical pivot. L330 responses from theta12 sources, symbol compatibility and first lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'abstract_support':len(seed),'physical_support':len(physical),
                      'pivot':[pivot,*physical[pivot]],'max_num':max_num,'max_den':max_den}))


if __name__=='__main__':main()
