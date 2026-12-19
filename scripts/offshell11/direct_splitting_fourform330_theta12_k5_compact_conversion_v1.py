#!/usr/bin/env python3
"""Compress the archived exact theta12 k5 highest bases without losing proof data."""
import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import exact_residual
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    BASE,MAGIC,read_compact,columns_at_weight,SOURCE_TYPES)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args()
    original=BASE/f'theta12_source_highest_fast_k5_{args.label}.json'
    matrix=BASE/f'theta12_sparse_kernel_k5_{args.label}.bin'
    data=json.loads(original.read_text())
    assert data['passed'] and data['radical_degree']==5
    assert data['external_type']==args.label
    columns=columns_at_weight(12,5,SOURCE_TYPES[args.label])
    width=len(columns);copies=data['multiplicity']
    assert width==data['weight_columns']
    index={key:i for i,key in enumerate(columns)}
    basis=[]
    for seed in data['basis']:
        vector=[0]*width
        for radical,active,coefficient in seed:
            col=index[tuple(radical),tuple(active)]
            assert not vector[col]
            assert -(1<<31)<=coefficient<(1<<31)
            vector[col]=coefficient
        basis.append(vector)
    assert len(basis)==copies
    residual=exact_residual(matrix,basis)
    out=BASE/f'theta12_source_highest_compact_k5_{args.label}_v1.json'
    binary=out.with_suffix('.bin')
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,12,5,width,copies))
        for vector in basis:handle.write(struct.pack(f'<{width}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector) for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-k5-compact-conversion-v1',
            'passed':True,'degree':12,'radical_degree':5,'type':args.label,
            'weight_columns':width,'multiplicity':copies,
            'support_sizes':[sum(bool(x) for x in vector) for vector in basis],
            'exact_raising_residual':residual,
            'basis_binary':str(binary.relative_to(ROOT)),'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in (original,matrix)},
            'boundary':'Byte-compact exact re-encoding of the archived highest basis, checked against every raising row. No j4 symbol image or first lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'binary_sha256':sha(binary),'width':width,'copies':copies,
                      'max_support':max(report['support_sizes'])}))


if __name__=='__main__':main()
