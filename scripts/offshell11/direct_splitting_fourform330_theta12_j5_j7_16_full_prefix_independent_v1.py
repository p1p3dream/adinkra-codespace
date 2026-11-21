#!/usr/bin/env python3
"""Blockwise replay of exact grade-five identities without the j7 assembler."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_on_j6_gate_mod_v1 import (
    assemble_j5,BASE,BRANCHES,SOURCE7)
from direct_splitting_fourform330_theta12_j4_full_first_lift_j6_mod_v1 import CORRECTION7

IN=BASE/'theta12_j5_j7_16_full_prefix_exact_v1.json'
OUT=BASE/'theta12_j5_j7_16_full_prefix_independent_v1.json'
SOURCE8={'36':0,'84p':22,'84n':54,'126':86}
CORRECTION8={'36':0,'84p':50,'84n':119,'126':188}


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
    assert exact['passed'] and len(exact['five_scalar_row_identities'])==5
    weights=[]
    for coordinate,item in zip((0,2,4,6,8),exact['five_scalar_row_identities']):
        assert item['scalar_coordinate']==coordinate
        w=[Fraction(0)]*4128
        for row,numerator,denominator in item['terms']:
            assert not w[row]
            w[row]=Fraction(numerator,denominator)
        weights.append(w)
    old,scalar,paths=assemble_j5()
    assert len(old)==3500 and all(len(row)==1746 for row in old)
    response=[[sum(w[row]*old[row][col]
                   for row in range(3500) if w[row] and old[row][col])
               for col in range(1746)]+[Fraction(0)]*387 for w in weights]
    for target,rowstart,count in (('16',3500,72),('128',3644,106)):
        for _,branch in BRANCHES:
            for k,colstart in ((7,1282+SOURCE7[branch]),
                               (8,1746+SOURCE8[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j7_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,weights,path,rowstart,colstart,count)
    for _,branch in BRANCHES:
        for mode,k,colstart in (
                ('momentum',7,1282+SOURCE7[branch]),
                ('correction',7,1465+CORRECTION7[branch]),
                ('correction',8,1875+CORRECTION8[branch])):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j7_16_compact_v1.json'
            paths.append(path)
            add_block(response,weights,path,3856,colstart,136)
    expected=[scalar[i]+[Fraction(0)]*387 for i in (0,2,4,6,8)]
    for coordinate in range(5):
        assert response[coordinate]==expected[coordinate]
        assert any(expected[coordinate])
    report={'schema':'direct-splitting-fourform330-theta12-j5-j7-16-full-prefix-independent-v1',
            'passed':True,'identity_count':5,'columns_replayed':2133,
            'all_columns_exact_equal':True,
            'identity_supports':[sum(bool(x) for x in w) for w in weights],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of five fixed-momentum strict-parent grade-five scalar identities. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identities':5,'columns':2133,
                      'supports':report['identity_supports']}))


if __name__=='__main__':main()
