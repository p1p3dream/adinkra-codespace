#!/usr/bin/env python3
"""Blockwise replay of exact j4 scalar identities without the prefix assembler."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_on_j5_gate_mod_v1 import (
    assemble_scalar,BASE,BRANCHES,OFFSETS6_SOURCE)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_CORRECTION)

IN=BASE/'theta12_j4_j6_16_full_prefix_exact_v1.json'
OUT=BASE/'theta12_j4_j6_16_full_prefix_independent_v1.json'
SOURCE7={'36':0,'84p':34,'84n':81,'126':128}
CORRECTION7={'36':0,'84p':51,'84n':124,'126':197}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_block(response,weights,path,rowstart,colstart,count):
    data=json.loads(path.read_text())
    assert data['passed'] and data['target_rows']==count
    for copy,values in enumerate(data['projected_values_rational_pairs']):
        for i,(re,im) in enumerate(values):
            real,imag=Fraction(*re),Fraction(*im)
            for coordinate,w in enumerate(weights):
                response[coordinate][colstart+copy]+=(
                    w[rowstart+2*i]*real+w[rowstart+2*i+1]*imag)


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed'] and len(exact['two_scalar_row_identities'])==2
    weights=[]
    for coordinate,item in zip((0,2),exact['two_scalar_row_identities']):
        assert item['scalar_coordinate']==coordinate
        w=[Fraction(0)]*3112
        for row,numerator,denominator in item['terms']:
            assert not w[row]
            w[row]=Fraction(numerator,denominator)
        weights.append(w)
    old,scalar,paths=assemble_scalar()
    assert len(old)==2388 and all(len(row)==1282 for row in old)
    response=[[sum(w[row]*old[row][col]
                   for row in range(2388) if w[row] and old[row][col])
               for col in range(1282)]+[Fraction(0)]*464 for w in weights]
    for target,rowstart,count in (('16',2388,96),('128',2580,130)):
        for _,branch in BRANCHES:
            for k,colstart in ((6,823+OFFSETS6_SOURCE[branch]),
                               (7,1282+SOURCE7[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j6_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,weights,path,rowstart,colstart,count)
    for _,branch in BRANCHES:
        for mode,k,colstart in (
                ('momentum',6,823+OFFSETS6_SOURCE[branch]),
                ('correction',6,1024+OFFSETS6_CORRECTION[branch]),
                ('correction',7,1465+CORRECTION7[branch])):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j6_16_compact_v1.json'
            paths.append(path)
            add_block(response,weights,path,2840,colstart,136)
    expected=[scalar[i]+[Fraction(0)]*464 for i in (0,2)]
    for coordinate in range(2):
        assert response[coordinate]==expected[coordinate]
        assert any(expected[coordinate])
    report={'schema':'direct-splitting-fourform330-theta12-j4-j6-16-full-prefix-independent-v1',
            'passed':True,'identity_count':2,'columns_replayed':1746,
            'leading_source_columns':816,'correction_columns':930,
            'all_columns_exact_equal':True,
            'identity_supports':[sum(bool(x) for x in w) for w in weights],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of two fixed-momentum strict-parent j4 scalar identities. No universal irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identities':2,'columns':1746,
                      'supports':report['identity_supports']}))


if __name__=='__main__':main()
