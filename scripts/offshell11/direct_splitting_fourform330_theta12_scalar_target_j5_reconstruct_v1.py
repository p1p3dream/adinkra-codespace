#!/usr/bin/env python3
"""Exact five-dimensional theta10 j5 scalar target and physical coordinates."""
import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import (
    read_mod,rational_reconstruct,exact_residual)
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,MAGIC64,read_compact,columns_at_weight)
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_theta4_scalar_target_basis import lie_residual
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPORT=BASE/'theta12_scalar_target_theta10_j5_sparse_v1.json'
MATRIX=BASE/'theta12_scalar_target_theta10_j5_sparse_v1.bin'
OUT=BASE/'theta12_scalar_target_theta10_j5_basis_v1.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def div(a,b):
    norm=b[0]*b[0]+b[1]*b[1]
    assert norm
    return ((a[0]*b[0]+a[1]*b[1])/norm,
            (a[1]*b[0]-a[0]*b[1])/norm)


def rank(rows):
    matrix=[[(Fraction(re),Fraction(im)) for re,im in row] for row in rows]
    pivots=0
    for col in range(5):
        chosen=next((r for r in range(pivots,len(matrix)) if any(matrix[r][col])),None)
        if chosen is None:continue
        matrix[pivots],matrix[chosen]=matrix[chosen],matrix[pivots]
        scale=div((Fraction(1),Fraction(0)),matrix[pivots][col])
        matrix[pivots]=[mul(scale,value) for value in matrix[pivots]]
        for r in range(pivots+1,len(matrix)):
            factor=matrix[r][col]
            if any(factor):
                matrix[r]=[(a[0]-b[0],a[1]-b[1])
                           for a,b in zip(matrix[r],
                                          [mul(factor,value) for value in matrix[pivots]])]
        pivots+=1
        if pivots==len(matrix):break
    return pivots


def determinant(rows):
    total=(0,0)
    for perm in itertools.permutations(range(5)):
        term=(1,0)
        for i,j in enumerate(perm):term=mul(term,rows[i][j])
        orientation=-1 if sum(perm[i]>perm[j] for i in range(5)
                              for j in range(i+1,5))&1 else 1
        total=(total[0]+orientation*term[0],total[1]+orientation*term[1])
    return total


def lie_residual_fast(source,h,i,j):
    """Same exterior Spin(9) action with the insertion sign computed by bit count."""
    spin=h[i]@h[j]/2
    action=[[(alpha,complex(spin[alpha,beta]))
             for alpha in range(32) if spin[alpha,beta]] for beta in range(32)]
    out=defaultdict(complex)
    for mask,value in source.items():
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            lower=-1 if (mask&(bit-1)).bit_count()&1 else 1
            old=mask^bit
            for alpha,coefficient in action[beta]:
                newbit=1<<alpha
                if old&newbit:continue
                upper=-1 if (old>>(alpha+1)).bit_count()&1 else 1
                out[old|newbit]+=value*coefficient*lower*upper
    return sum(value!=0 for value in out.values())


def main():
    export=json.loads(EXPORT.read_text())
    assert export['passed'] and export['binary_sha256']==sha(MATRIX)
    paths=[BASE/f'theta12_scalar_target_theta10_j5_sparse_v1_sorted_{variant}_p{prime}.bin'
           for variant,prime in (('fast2',65519),('fast2',65521),('fast3',65497))]
    mods=[read_mod(path) for path in paths]
    a=mods[0]
    assert all((a['width'],a['rank'],a['nullity'],a['rows'],a['free'])==(
        b['width'],b['rank'],b['nullity'],b['rows'],b['free']) for b in mods[1:])
    assert (a['width'],a['rank'],a['nullity'],a['rows'])==(
        export['weight_columns'],export['weight_columns']-5,5,export['raising_rows'])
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
        assert vector[free]>0 and all(-(1<<63)<=x<(1<<63) for x in vector)
        basis.append(vector)
    assert 2*max_num*max_den<modulus
    for i,free in enumerate(a['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(5) if j!=i)
    residual=exact_residual(MATRIX,basis)
    columns=columns_at_weight(10,5,(0,0,0,0))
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
            assert mask.bit_count()==10 and (mask&65535).bit_count()==5
            out[mask]+=value
        physical.append({mask:value for mask,value in out.items() if value})
    lie={f'{i},{j}':[lie_residual_fast(v,h,i,j) for v in physical]
         for i,j in itertools.combinations(range(9),2)}
    assert all(not any(values) for values in lie.values())
    masks=[];coordinates=[]
    for mask in sorted(set().union(*(set(v) for v in physical))):
        row=[image.gaussian(v.get(mask,0)) for v in physical]
        if rank([*coordinates,row])>len(coordinates):
            masks.append(mask);coordinates.append(row)
            if len(masks)==5:break
    assert len(masks)==5 and rank(coordinates)==5
    det=determinant(coordinates)
    assert any(det)
    binary=BASE/'theta12_scalar_target_theta10_j5_basis_v1.bin'
    maximum=max(abs(x) for vector in basis for x in vector)
    bits=32 if maximum<(1<<31) else 64
    code='i' if bits==32 else 'q'
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC if bits==32 else MAGIC64,
                                 1 if bits==32 else 2,10,5,a['width'],5))
        for vector in basis:handle.write(struct.pack(f'<{a["width"]}{code}',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector) for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j5-basis-v1',
            'passed':True,'target_theta_degree':10,'radical_degree':5,
            'invariant_dimension':5,'weight_columns':a['width'],'raising_rows':a['rows'],
            'rank':a['rank'],'primes':[b['prime'] for b in mods],
            'max_reduced_numerator':max_num,'max_reduced_denominator':max_den,
            'exact_raising_residual':residual,'all36_lie_residuals':lie,
            'abstract_basis_support':[sum(bool(x) for x in vector) for vector in basis],
            'physical_basis_support':[len(v) for v in physical],
            'coordinate_masks':masks,
            'coordinate_matrix':coordinates,
            'coordinate_determinant':list(det),
            'basis_integer_bits':bits,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (EXPORT,MATRIX,*paths,PHASE)},
            'boundary':'Complete five-dimensional j5 scalar target and five detecting physical coordinate masks. Source response and first lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':report['physical_basis_support'],
                      'masks':masks,
                      'determinant':report['coordinate_determinant']}))


if __name__=='__main__':main()
