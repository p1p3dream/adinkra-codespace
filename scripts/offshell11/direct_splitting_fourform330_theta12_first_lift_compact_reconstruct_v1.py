#!/usr/bin/env python3
"""Compact exact highest bases for the large theta12 first-lift sectors."""
import argparse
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
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import (
    read_mod,rational_reconstruct,exact_residual)
from direct_splitting_fourform330_theta12_first_lift_highest_export_v1 import (
    BASE,PRE,TARGET_TYPES,SOURCE_TYPES)

MAGIC=b'B4BAS001'
MAGIC64=b'B4BAS002'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(degree,k,weight):
    active=defaultdict(list)
    for word in itertools.combinations(range(16),degree-k):
        key=tuple(sum(spin.sw(i)[axis] for i in word) for axis in range(4))
        active[key].append(word)
    out=[]
    for radical in itertools.combinations(range(16),k):
        rweight=tuple(sum(spin.sw(i)[axis] for i in radical) for axis in range(4))
        need=tuple(weight[axis]-rweight[axis] for axis in range(4))
        out.extend((radical,word) for word in active.get(need,()))
    return out


def read_compact(path):
    with path.open('rb') as handle:
        magic,version,degree,k,width,nullity=struct.unpack('<8sIIIII',handle.read(28))
        if (magic,version) not in ((MAGIC,1),(MAGIC64,2)):
            raise AssertionError('basis magic/version')
        code='i' if version==1 else 'q'
        itemsize=4 if version==1 else 8
        vectors=[struct.unpack(f'<{width}{code}',handle.read(width*itemsize))
                 for _ in range(nullity)]
        if handle.read(1):raise AssertionError('basis trailing bytes')
    return {'degree':degree,'k':k,'width':width,'nullity':nullity,'vectors':vectors}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('degree',type=int,choices=(12,13,14))
    parser.add_argument('k',type=int)
    parser.add_argument('label')
    parser.add_argument('--primes',type=int,nargs='+',default=[65519,65521])
    parser.add_argument('--sorted',action='store_true')
    args=parser.parse_args()
    stem=(f'theta12_sparse_kernel_k{args.k}_{args.label}' if args.degree==12
          else f'theta{args.degree}_first_lift_sparse_k{args.k}_{args.label}_v1')
    export=BASE/f'{stem}.json';matrix=BASE/f'{stem}.bin'
    mod_paths=[BASE/f'{stem}_sorted_{"fast2" if prime in (65519,65521) else "fast3" if prime==65497 else "fast5"}_p{prime}.bin'
               if args.sorted else BASE/f'{stem}_p{prime}.bin'
               for prime in args.primes]
    assert len(set(args.primes))==len(args.primes) and len(mod_paths)>=2
    data=json.loads(export.read_text())
    assert data['passed'] and data['binary_sha256']==sha(matrix)
    mods=[read_mod(path) for path in mod_paths]
    a=mods[0]
    for b in mods[1:]:
        assert (a['width'],a['rank'],a['nullity'],a['rows'],a['free'])==(
            b['width'],b['rank'],b['nullity'],b['rows'],b['free'])
    assert (a['width'],a['rows'],a['nullity'])==(
        data['weight_columns'],data['raising_rows'],data['character_nullity'])
    types=TARGET_TYPES if args.degree==13 else SOURCE_TYPES
    columns=columns_at_weight(args.degree,args.k,types[args.label])
    assert len(columns)==a['width']
    residues=[list(vector) for vector in a['vectors']]
    modulus=a['prime']
    for b in mods[1:]:
        inverse=pow(modulus,-1,b['prime'])
        for previous,new in zip(residues,b['vectors']):
            for index,(x,y) in enumerate(zip(previous,new)):
                previous[index]=x+modulus*(((y-x)*inverse)%b['prime'])
        modulus*=b['prime']
    basis=[];supports=[];max_num=max_den=max_coeff=0
    for free,residue in zip(a['free'],residues):
        rational=[rational_reconstruct(x,modulus) for x in residue]
        max_num=max(max_num,max(abs(x.numerator) for x in rational))
        max_den=max(max_den,max(x.denominator for x in rational))
        denominator=math.lcm(*(x.denominator for x in rational))
        integers=[int(x*denominator) for x in rational]
        divisor=math.gcd(*integers)
        integers=[x//divisor for x in integers]
        assert integers[free]>0
        assert all(-(1<<63)<=x<(1<<63) for x in integers)
        max_coeff=max(max_coeff,max(map(abs,integers)))
        supports.append(sum(bool(x) for x in integers))
        basis.append(integers)
    assert 2*max_num*max_den<modulus
    for i,free in enumerate(a['free']):
        assert basis[i][free]>0 and all(basis[j][free]==0 for j in range(len(basis)) if j!=i)
    residual=exact_residual(matrix,basis)
    out=(BASE/f'theta12_source_highest_compact_k{args.k}_{args.label}_v1.json'
         if args.degree==12 else
         BASE/f'theta{args.degree}_first_lift_highest_compact_k{args.k}_{args.label}_v1.json')
    binary=out.with_suffix('.bin')
    bits=32 if max_coeff<(1<<31) else 64
    code='i' if bits==32 else 'q'
    magic=MAGIC if bits==32 else MAGIC64
    version=1 if bits==32 else 2
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',magic,version,args.degree,args.k,a['width'],len(basis)))
        for vector in basis:handle.write(struct.pack(f'<{a["width"]}{code}',*vector))
    assert read_compact(binary)['vectors']==[tuple(x) for x in basis]
    preflight=(BASE/'theta12_lift_preflight.json' if args.degree==12 else PRE)
    report={'schema':('direct-splitting-fourform330-theta12-source-highest-compact-v1'
                      if args.degree==12 else
                      'direct-splitting-fourform330-theta12-first-lift-highest-compact-v1'),
            'passed':True,'degree':args.degree,'radical_degree':args.k,'type':args.label,
            'weight_columns':a['width'],'raising_rows':a['rows'],'rank':a['rank'],
            'multiplicity':len(basis),'support_sizes':supports,
            'max_reduced_numerator':max_num,'max_reduced_denominator':max_den,
            'max_integer_coefficient':max_coeff,
            'basis_integer_bits':bits,
            'primes':args.primes,'sorted_row_basis':args.sorted,'crt_modulus':modulus,
            'exact_raising_residual':residual,
            'basis_binary':str(binary.relative_to(ROOT)),'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (preflight,export,matrix,*mod_paths)},
            'boundary':'Complete exact abstract highest basis in compact signed-integer storage, not a physical target pairing or first-lift operator image.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'binary_sha256':sha(binary),'rank':a['rank'],
                      'nullity':len(basis),'max_num':max_num,'max_den':max_den,
                      'max_integer':max_coeff,'max_support':max(supports)}))


if __name__=='__main__':main()
