#!/usr/bin/env python3
"""Convert already certified theta12 k6 highest bases to compact binary form."""
import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,MAGIC64,read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args()
    source=BASE/f'theta12_source_highest_fast_k6_{args.label}.json'
    data=json.loads(source.read_text())
    assert data['passed'] and data['radical_degree']==6
    assert data['external_type']==args.label
    columns=columns_at_weight(12,6,SOURCE_TYPES[args.label])
    assert len(columns)==data['weight_columns']
    index={key:i for i,key in enumerate(columns)}
    vectors=[];supports=[];max_coefficient=0
    for seed in data['basis']:
        vector=[0]*len(columns)
        for radical,active,value in seed:
            col=index[tuple(radical),tuple(active)]
            assert not vector[col] and value
            vector[col]=value
            max_coefficient=max(max_coefficient,abs(value))
        assert sum(bool(x) for x in vector)==len(seed)
        vectors.append(vector);supports.append(len(seed))
    assert len(vectors)==data['multiplicity']
    bits=32 if max_coefficient<(1<<31) else 64
    assert max_coefficient<(1<<63)
    code='i' if bits==32 else 'q'
    magic=MAGIC if bits==32 else MAGIC64
    version=1 if bits==32 else 2
    out=BASE/f'theta12_source_highest_compact_k6_{args.label}_v1.json'
    binary=out.with_suffix('.bin')
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',magic,version,12,6,len(columns),len(vectors)))
        for vector in vectors:
            handle.write(struct.pack(f'<{len(columns)}{code}',*vector))
    assert read_compact(binary)['vectors']==[tuple(x) for x in vectors]
    report={'schema':'direct-splitting-fourform330-theta12-k6-compact-from-fast-v1',
            'passed':True,'degree':12,'radical_degree':6,
            'type':args.label,'weight_columns':len(columns),
            'multiplicity':len(vectors),'support_sizes':supports,
            'max_integer_coefficient':max_coefficient,'basis_integer_bits':bits,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(source.relative_to(ROOT)):sha(source)},
            'boundary':'Byte-preserving compact conversion of an already exact-certified highest basis. Not a new raising certificate or operator image.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'binary_sha256':sha(binary),'copies':len(vectors),
                      'max_integer':max_coefficient}))


if __name__=='__main__':main()
