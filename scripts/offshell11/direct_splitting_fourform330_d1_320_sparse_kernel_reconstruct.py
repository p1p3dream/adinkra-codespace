#!/usr/bin/env python3
"""CRT reconstruct and exactly certify Spin9 highest kernels from modular bases."""
import argparse
import hashlib
import json
import math
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_theta10_source_highest import columns_at_weight
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def read_mod(path):
    with path.open('rb') as f:
        if f.read(8)!=b'B4MOD001':raise AssertionError('modular magic')
        version,prime,width,rank,nullity,nrows=struct.unpack('<6I',f.read(24))
        if version!=1:raise AssertionError('modular version')
        vectors=[];free=[]
        for _ in range(nullity):
            free.append(struct.unpack('<I',f.read(4))[0])
            vectors.append(struct.unpack(f'<{width}I',f.read(width*4)))
        if f.read(1):raise AssertionError('modular trailing data')
    return {'prime':prime,'width':width,'rank':rank,'nullity':nullity,
            'rows':nrows,'free':free,'vectors':vectors}


def rational_reconstruct(residue,modulus):
    if not residue:return Fraction(0)
    bound=math.isqrt((modulus-1)//2)
    r0,r1=modulus,residue
    s0,s1=0,1
    while abs(r1)>bound:
        quotient=r0//r1
        r0,r1=r1,r0-quotient*r1
        s0,s1=s1,s0-quotient*s1
    if s1<0:r1,s1=-r1,-s1
    if not s1 or abs(r1)>bound or s1>bound or math.gcd(r1,s1)!=1:
        raise ValueError('rational reconstruction bound')
    if (r1-residue*s1)%modulus:
        raise ValueError('rational reconstruction congruence')
    return Fraction(r1,s1)


def exact_residual(matrix_path,basis):
    with matrix_path.open('rb') as f:
        if f.read(8)!=b'B4KERN01':raise AssertionError('matrix magic')
        version,width,nrows,nnz=struct.unpack('<IIIQ',f.read(20))
        if version!=1 or any(len(v)!=width for v in basis):
            raise AssertionError('matrix/basis width')
        checked=0;mutation=None
        for row_index in range(nrows):
            count=struct.unpack('<I',f.read(4))[0]
            row=[struct.unpack('<Ii',f.read(8)) for _ in range(count)]
            checked+=count
            for index,vector in enumerate(basis):
                if sum(coefficient*vector[column] for column,coefficient in row):
                    raise AssertionError(('exact raising residual',index))
                if mutation is None:
                    for column,_ in row:
                        if vector[column]:
                            mutation={'row':row_index,'column':column,
                                      'kernel_vector':index,
                                      'single_entry_plus_one_residual':vector[column]}
                            break
        if checked!=nnz or f.read(1):raise AssertionError('matrix size')
    if mutation is None:raise AssertionError('mutation not detected')
    return {'rows':nrows,'nonzero_entries':checked,'kernel_vectors':len(basis),
            'single_entry_mutation_control':mutation}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4,5))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('primes',type=int,nargs='+')
    args=parser.parse_args()
    stem=f'theta10_sparse_kernel_k{args.k}_{args.label}'
    export=BASE/f'{stem}.json'
    matrix=BASE/f'{stem}.bin'
    ex=json.loads(export.read_text())
    if not ex['passed'] or ex['binary_sha256']!=sha(matrix):
        raise AssertionError('export binding')
    mod_paths=[BASE/f'{stem}_p{prime}.bin' for prime in args.primes]
    mods=[read_mod(path) for path in mod_paths]
    if len(set(args.primes))!=len(args.primes):raise AssertionError('duplicate primes')
    first=mods[0]
    for other in mods[1:]:
        if (other['width'],other['rank'],other['nullity'],other['rows'],other['free']) != (
                first['width'],first['rank'],first['nullity'],first['rows'],first['free']):
            raise AssertionError('modular pivot or rank discrepancy')
    if first['width']!=ex['weight_columns'] or first['rows']!=ex['raising_rows']:
        raise AssertionError('modular/export size')
    residues=[list(vector) for vector in first['vectors']]
    modulus=first['prime']
    for other in mods[1:]:
        inverse=pow(modulus,-1,other['prime'])
        for vector,residue in zip(other['vectors'],residues):
            for index,(prior,new) in enumerate(zip(residue,vector)):
                factor=((new-prior)*inverse)%other['prime']
                residue[index]=prior+modulus*factor
        modulus*=other['prime']
    columns=columns_at_weight(args.k,TARGETS[args.label])
    if len(columns)!=first['width']:raise AssertionError('column order')
    basis=[];supports=[];max_coefficient=0;max_denominator=0
    max_reduced_numerator=0;max_reduced_denominator=0
    for free,residue in zip(first['free'],residues):
        rational=[rational_reconstruct(value,modulus) for value in residue]
        max_reduced_numerator=max(max_reduced_numerator,max(abs(x.numerator) for x in rational))
        max_reduced_denominator=max(max_reduced_denominator,max(x.denominator for x in rational))
        denominator=math.lcm(*(x.denominator for x in rational))
        integers=[int(x*denominator) for x in rational]
        divisor=math.gcd(*integers)
        integers=[x//divisor for x in integers]
        if integers[free]<=0:raise AssertionError('primitive free coordinate')
        basis.append(integers)
        supports.append(sum(bool(x) for x in integers))
        max_coefficient=max(max_coefficient,max(map(abs,integers)))
        max_denominator=max(max_denominator,denominator)
    exact_check=exact_residual(matrix,basis)
    if len(basis)!=first['width']-first['rank']:
        raise AssertionError('kernel dimension')
    preflight_path=BASE/'theta10_lift_preflight.json'
    preflight=json.loads(preflight_path.read_text())
    expected=preflight['theta10_source_by_radical_degree'][args.k][args.label]
    if len(basis)!=expected:raise AssertionError('character multiplicity')
    if 2*max_reduced_numerator*max_reduced_denominator>=modulus:
        raise AssertionError('CRT rational uniqueness bound')
    # Distinct free columns certify independence. Modular rank bounds the
    # characteristic-zero kernel dimension above; exact vectors attain it.
    for i,free in enumerate(first['free']):
        if basis[i][free]==0 or any(basis[j][free] for j in range(len(basis)) if j!=i):
            raise AssertionError('free-coordinate independence')
    encoded=[[[list(radical),list(active),coefficient]
              for (radical,active),coefficient in zip(columns,vector) if coefficient]
             for vector in basis]
    output=BASE/f'theta10_source_highest_fast_k{args.k}_{args.label}.json'
    report={'schema':'direct-splitting-fourform330-theta10-fast-highest-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'weight_columns':first['width'],'raising_rows':first['rows'],
            'rank':first['rank'],'multiplicity':len(basis),'basis':encoded,
            'basis_supports':supports,'max_primitive_coefficient':max_coefficient,
            'max_rational_denominator':max_denominator,'crt_modulus':modulus,
            'max_reduced_numerator':max_reduced_numerator,
            'max_reduced_denominator':max_reduced_denominator,
            'twice_numerator_denominator_bound':2*max_reduced_numerator*max_reduced_denominator,
            'rational_reconstruction_bound':math.isqrt((modulus-1)//2),
            'exact_raising_residual':exact_check,
            'free_columns':first['free'],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in [export,matrix,*mod_paths,preflight_path]},
            'proof':'Exact independent basis vectors plus modular rank lower bound '
                    'give exact characteristic-zero nullity and completeness.',
            'boundary':'Abstract highest source only. Physical external transport, '
                       'adjoint correction image and theta-ten lift remain separate.'}
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(output.relative_to(ROOT)),'sha256':sha(output),
                      'rank':first['rank'],'multiplicity':len(basis),
                      'max_coefficient':max_coefficient,
                      'max_denominator':max_denominator,'supports':supports}),flush=True)


if __name__=='__main__':main()
