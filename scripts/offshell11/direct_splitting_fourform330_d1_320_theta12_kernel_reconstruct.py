#!/usr/bin/env python3
"""CRT reconstruct and exactly certify degree-twelve highest kernels."""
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
from direct_splitting_fourform330_d1_320_theta12_source_highest import columns_at_weight
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_lift_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4,5,6))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('primes',type=int,nargs='+')
    parser.add_argument('--compact',action='store_true')
    args=parser.parse_args()
    assert len(set(args.primes))==len(args.primes)
    stem=f'theta12_sparse_kernel_k{args.k}_{args.label}'
    export=BASE/f'{stem}.json';matrix=BASE/f'{stem}.bin'
    ex=json.loads(export.read_text());assert ex['passed'] and ex['binary_sha256']==sha(matrix)
    mod_paths=[BASE/f'{stem}_p{p}.bin' for p in args.primes]
    mods=[read_mod(p) for p in mod_paths]
    first=mods[0]
    for other in mods[1:]:
        assert (other['width'],other['rank'],other['nullity'],other['rows'],other['free'])==(
            first['width'],first['rank'],first['nullity'],first['rows'],first['free'])
    assert first['width']==ex['weight_columns'] and first['rows']==ex['raising_rows']
    residues=[list(v) for v in first['vectors']]
    modulus=first['prime']
    for other in mods[1:]:
        inv=pow(modulus,-1,other['prime'])
        for vector,residue in zip(other['vectors'],residues):
            for i,(old,new) in enumerate(zip(residue,vector)):
                residue[i]=old+modulus*(((new-old)*inv)%other['prime'])
        modulus*=other['prime']
    columns=columns_at_weight(args.k,TARGETS[args.label]);assert len(columns)==first['width']
    basis=[];supports=[];max_num=max_den=0
    for free,residue in zip(first['free'],residues):
        rational=[rational_reconstruct(v,modulus) for v in residue]
        max_num=max(max_num,max(abs(x.numerator) for x in rational))
        max_den=max(max_den,max(x.denominator for x in rational))
        common=math.lcm(*(x.denominator for x in rational))
        integer=[int(x*common) for x in rational]
        divisor=math.gcd(*integer)
        integer=[v//divisor for v in integer]
        assert integer[free]>0
        basis.append(integer);supports.append(sum(bool(v) for v in integer))
    assert 2*max_num*max_den<modulus
    check=exact_residual(matrix,basis)
    expected=json.loads(PRE.read_text())['theta12_source_by_radical_degree'][args.k][args.label]
    assert len(basis)==expected==first['width']-first['rank']
    for i,free in enumerate(first['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(len(basis)) if j!=i)
    encoded=[[[list(radical),list(active),coefficient]
              for (radical,active),coefficient in zip(columns,vector) if coefficient]
             for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-fast-highest-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'weight_columns':first['width'],'raising_rows':first['rows'],
            'rank':first['rank'],'multiplicity':len(basis),'basis':encoded,
            'basis_supports':supports,'free_columns':first['free'],
            'crt_modulus':modulus,'max_reduced_numerator':max_num,
            'max_reduced_denominator':max_den,
            'twice_numerator_denominator_bound':2*max_num*max_den,
            'exact_raising_residual':check,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in [export,matrix,*mod_paths,PRE]},
            'proof':'Modular rank lower-bounds characteristic-zero rank. Exact independent kernel vectors attain the complementary character multiplicity; the CRT bound makes rational reconstruction unique.',
            'boundary':'Abstract highest sources only. Physical transport and theta12 lift remain separate.'}
    out=BASE/f'theta12_source_highest_fast_k{args.k}_{args.label}.json'
    out.write_text((json.dumps(report,separators=(',',':'),sort_keys=True)
                    if args.compact else json.dumps(report,indent=2,sort_keys=True))+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'multiplicity':len(basis),'supports':supports,
                      'max_num':max_num,'max_den':max_den}),flush=True)


if __name__=='__main__':main()
