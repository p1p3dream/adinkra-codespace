#!/usr/bin/env python3
"""Complete exact grade-nine source highest bases by the grade-three factor swap."""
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
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args();label=args.label
    old_path=BASE/f'theta12_source_highest_fast_k3_{label}.json'
    old=json.loads(old_path.read_text())
    char=json.loads(CHAR.read_text())
    expected=char['radical_graded_counts']['theta12_leading_source'][9][label]
    assert old['passed'] and old['radical_degree']==3
    assert old['external_type']==label and old['multiplicity']==expected
    columns=columns_at_weight(12,9,SOURCE_TYPES[label])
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
    assert [sum(bool(x) for x in v) for v in basis]==old['basis_supports']
    residual=[raising_residual(columns,v) for v in basis]
    assert all(x==0 for x in residual)
    maximum=max(abs(x) for v in basis for x in v)
    assert maximum<(1<<31)
    out=BASE/f'theta12_source_highest_compact_k9_{label}_v1.json'
    binary=out.with_suffix('.bin')
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,12,9,len(columns),len(basis)))
        for vector in basis:
            handle.write(struct.pack(f'<{len(columns)}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(v) for v in basis]
    report={'schema':'direct-splitting-fourform330-theta12-source-k9-swap-v1',
            'passed':True,'degree':12,'radical_degree':9,'type':label,
            'weight_columns':len(columns),'raising_rows':old['raising_rows'],
            'rank':old['rank'],'multiplicity':len(basis),
            'support_sizes':old['basis_supports'],
            'max_integer_coefficient':maximum,
            'factor_swap_is_permutation':True,
            'exact_raising_residuals':residual,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (old_path,CHAR,Path(__file__))},
            'boundary':'Complete exact abstract grade-nine source highest basis by invertible grade-three factor swap and character equality. Physical source response, symbol and first lift remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'binary_sha256':sha(binary),
                      'type':label,'multiplicity':len(basis)}),flush=True)


if __name__=='__main__':main()
