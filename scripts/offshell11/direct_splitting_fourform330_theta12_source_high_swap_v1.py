#!/usr/bin/env python3
"""Complete exact theta12 source bases at grades ten through twelve by factor swap."""
import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,read_compact,columns_at_weight,SOURCE_TYPES)
from direct_splitting_fourform330_theta12_scalar_target_j6_swap_v1 import raising_residual

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(10,11,12))
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args();k=args.k;label=args.label;old_k=12-k
    old_path=BASE/f'theta12_source_highest_{"fast_" if old_k==2 else ""}k{old_k}_{label}.json'
    old=json.loads(old_path.read_text())
    char=json.loads(CHAR.read_text())
    expected=char['radical_graded_counts']['theta12_leading_source'][k][label]
    assert old['passed'] and old['radical_degree']==old_k
    assert old['external_type']==label and old['multiplicity']==expected
    assert expected>0
    columns=columns_at_weight(12,k,SOURCE_TYPES[label])
    assert len(columns)==old['weight_columns']
    lookup={key:i for i,key in enumerate(columns)}
    basis=[]
    for old_vector in old['basis']:
        vector=[0]*len(columns)
        for radical,active,coefficient in old_vector:
            col=lookup[tuple(active),tuple(radical)]
            assert not vector[col]
            vector[col]=coefficient
        basis.append(vector)
    supports=[sum(bool(x) for x in v) for v in basis]
    if 'basis_supports' in old:assert supports==old['basis_supports']
    residual=[raising_residual(columns,v) for v in basis]
    assert all(x==0 for x in residual)
    maximum=max(abs(x) for v in basis for x in v)
    assert maximum<(1<<31)
    out=BASE/f'theta12_source_highest_compact_k{k}_{label}_v1.json'
    binary=out.with_suffix('.bin')
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,12,k,len(columns),len(basis)))
        for vector in basis:handle.write(struct.pack(f'<{len(columns)}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(v) for v in basis]
    report={'schema':'direct-splitting-fourform330-theta12-source-high-swap-v1',
            'passed':True,'degree':12,'radical_degree':k,'type':label,
            'weight_columns':len(columns),'raising_rows':old['raising_rows'],
            'rank':old['rank'],'multiplicity':len(basis),
            'support_sizes':supports,'max_integer_coefficient':maximum,
            'factor_swap_is_permutation':True,'exact_raising_residuals':residual,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (old_path,CHAR,Path(__file__))},
            'boundary':'Complete exact abstract high-grade source basis by invertible exterior-factor swap and character equality. Physical response and first lift remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'k':k,'type':label,
                      'multiplicity':len(basis)}))


if __name__=='__main__':main()
