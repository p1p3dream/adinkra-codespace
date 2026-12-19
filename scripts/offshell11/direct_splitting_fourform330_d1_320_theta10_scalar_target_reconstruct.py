#!/usr/bin/env python3
"""CRT certify complete degree-eight scalar targets in radical grades 1 to 4."""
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
from direct_splitting_fourform330_d1_320_theta10_scalar_target_all import columns_at_weight

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta10_leading_scalar_target_character.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(0,1,2,3,4))
    parser.add_argument('primes',type=int,nargs='+')
    args=parser.parse_args()
    assert len(set(args.primes))==len(args.primes)
    stem=f'theta10_scalar_target_sparse_j{args.j}'
    export=BASE/f'{stem}.json';matrix=BASE/f'{stem}.bin'
    ex=json.loads(export.read_text());assert ex['passed'] and ex['binary_sha256']==sha(matrix)
    paths=[BASE/f'{stem}_p{p}.bin' for p in args.primes]
    mods=[read_mod(p) for p in paths];first=mods[0]
    for other in mods[1:]:
        assert (other['width'],other['rank'],other['nullity'],other['rows'],other['free'])==(
            first['width'],first['rank'],first['nullity'],first['rows'],first['free'])
    residues=[list(v) for v in first['vectors']];modulus=first['prime']
    for other in mods[1:]:
        inv=pow(modulus,-1,other['prime'])
        for vector,residue in zip(other['vectors'],residues):
            for i,(old,new) in enumerate(zip(residue,vector)):
                residue[i]=old+modulus*(((new-old)*inv)%other['prime'])
        modulus*=other['prime']
    columns=columns_at_weight(args.j);assert len(columns)==first['width']
    basis=[];supports=[];max_num=max_den=0
    for free,residue in zip(first['free'],residues):
        rational=[rational_reconstruct(v,modulus) for v in residue]
        max_num=max(max_num,max(abs(x.numerator) for x in rational))
        max_den=max(max_den,max(x.denominator for x in rational))
        common=math.lcm(*(x.denominator for x in rational))
        integer=[int(x*common) for x in rational]
        divisor=math.gcd(*integer);integer=[x//divisor for x in integer]
        assert integer[free]>0
        basis.append(integer);supports.append(sum(bool(x) for x in integer))
    assert 2*max_num*max_den<modulus
    check=exact_residual(matrix,basis)
    expected=json.loads(CHAR.read_text())['by_radical_degree'][args.j]['scalar_multiplicity']
    assert len(basis)==expected==first['width']-first['rank']
    for i,free in enumerate(first['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(len(basis)) if j!=i)
    report={'schema':'direct-splitting-fourform330-theta10-scalar-target-highest-v1',
            'passed':True,'radical_degree':args.j,'weight_columns':first['width'],
            'raising_rows':first['rows'],'rank':first['rank'],
            'invariant_dimension':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector) if coefficient]
                     for vector in basis],
            'basis_supports':supports,'free_columns':first['free'],
            'crt_modulus':modulus,'max_reduced_numerator':max_num,
            'max_reduced_denominator':max_den,
            'twice_numerator_denominator_bound':2*max_num*max_den,
            'exact_raising_residual':check,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in [export,matrix,*paths,CHAR]},
            'proof':'Exact independent kernel vectors, modular rank and B4 character certify complete rational highest basis.',
            'boundary':'Abstract degree-eight scalar target only. Physical coordinate injection and L330 source map remain separate.'}
    out=BASE/f'theta10_scalar_target_highest_j{args.j}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'dimension':len(basis),'supports':supports}),flush=True)


if __name__=='__main__':main()
