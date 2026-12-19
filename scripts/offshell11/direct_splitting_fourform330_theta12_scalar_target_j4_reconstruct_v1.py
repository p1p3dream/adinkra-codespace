#!/usr/bin/env python3
"""Exact two-dimensional theta10 j4 scalar target and physical coordinates."""
import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import (
    read_mod,rational_reconstruct,exact_residual)
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,read_compact,columns_at_weight)
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_theta4_scalar_target_basis import lie_residual
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPORT=BASE/'theta12_scalar_target_theta10_j4_sparse_v1.json'
MATRIX=BASE/'theta12_scalar_target_theta10_j4_sparse_v1.bin'
OUT=BASE/'theta12_scalar_target_theta10_j4_basis_v1.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    export=json.loads(EXPORT.read_text())
    assert export['passed'] and export['binary_sha256']==sha(MATRIX)
    paths=[BASE/f'theta12_scalar_target_theta10_j4_sparse_v1_sorted_{variant}_p{prime}.bin'
           for variant,prime in (('fast2',65519),('fast2',65521),('fast3',65497))]
    mods=[read_mod(path) for path in paths]
    a=mods[0]
    assert all((a['width'],a['rank'],a['nullity'],a['rows'],a['free'])==(
        b['width'],b['rank'],b['nullity'],b['rows'],b['free']) for b in mods[1:])
    assert (a['width'],a['rank'],a['nullity'],a['rows'])==(97664,97662,2,257782)
    residues=[list(vector) for vector in a['vectors']]
    modulus=a['prime']
    for b in mods[1:]:
        inverse=pow(modulus,-1,b['prime'])
        for previous,new in zip(residues,b['vectors']):
            for index,(x,y) in enumerate(zip(previous,new)):
                previous[index]=x+modulus*(((y-x)*inverse)%b['prime'])
        modulus*=b['prime']
    basis=[];max_num=max_den=0
    for free,residue in zip(a['free'],residues):
        rational=[rational_reconstruct(x,modulus) for x in residue]
        max_num=max(max_num,max(abs(x.numerator) for x in rational))
        max_den=max(max_den,max(x.denominator for x in rational))
        denominator=math.lcm(*(x.denominator for x in rational))
        vector=[int(x*denominator) for x in rational]
        divisor=math.gcd(*vector);vector=[x//divisor for x in vector]
        assert vector[free]>0 and all(-(1<<31)<=x<(1<<31) for x in vector)
        basis.append(vector)
    assert 2*max_num*max_den<modulus
    for i,free in enumerate(a['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(2) if j!=i)
    residual=exact_residual(MATRIX,basis)
    columns=columns_at_weight(10,4,(0,0,0,0))
    assert len(columns)==a['width']
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();maps=image.spinor_maps(g,c,phase,charge.charge_dual())
    physical=[]
    for vector in basis:
        out=defaultdict(complex)
        for (radical,active),coefficient in zip(columns,vector):
            if not coefficient:continue
            parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            labels=[i for i,_ in parts]
            orientation=sign(labels);assert orientation
            value=complex(coefficient*orientation)
            for _,factor in parts:value*=complex(*factor)
            mask=sum(1<<i for i in labels)
            assert mask.bit_count()==10 and (mask&65535).bit_count()==4
            out[mask]+=value
        physical.append({mask:value for mask,value in out.items() if value})
    lie={f'{i},{j}':[lie_residual(v,h,i,j) for v in physical]
         for i,j in itertools.combinations(range(9),2)}
    assert all(not any(values) for values in lie.values())
    first=min(set(physical[0])|set(physical[1]))
    second=next(mask for mask in sorted(set(physical[0])|set(physical[1]))
                if mask!=first and physical[0].get(first,0)*physical[1].get(mask,0)-
                   physical[1].get(first,0)*physical[0].get(mask,0))
    coordinates=[[image.gaussian(v.get(mask,0)) for v in physical]
                 for mask in (first,second)]
    determinant=physical[0].get(first,0)*physical[1].get(second,0)-\
                physical[1].get(first,0)*physical[0].get(second,0)
    assert determinant
    binary=BASE/'theta12_scalar_target_theta10_j4_basis_v1.bin'
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,10,4,a['width'],2))
        for vector in basis:handle.write(struct.pack(f'<{a["width"]}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector) for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j4-basis-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':4,
            'invariant_dimension':2,'weight_columns':a['width'],'raising_rows':a['rows'],
            'rank':a['rank'],'primes':[b['prime'] for b in mods],
            'max_reduced_numerator':max_num,'max_reduced_denominator':max_den,
            'exact_raising_residual':residual,'all36_lie_residuals':lie,
            'abstract_basis_support':[sum(bool(x) for x in vector) for vector in basis],
            'physical_basis_support':[len(v) for v in physical],
            'coordinate_masks':[first,second],
            'coordinate_matrix':coordinates,
            'coordinate_determinant':list(image.gaussian(determinant)),
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (EXPORT,MATRIX,*paths,PHASE)},
            'boundary':'Complete two-dimensional j4 scalar target and two detecting physical coordinate masks. Source response and first lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':report['physical_basis_support'],
                      'masks':[first,second],
                      'determinant':report['coordinate_determinant']}))


if __name__=='__main__':main()
