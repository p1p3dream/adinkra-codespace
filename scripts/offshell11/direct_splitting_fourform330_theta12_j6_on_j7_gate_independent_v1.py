#!/usr/bin/env python3
"""Blockwise replay of grade-six scalar identities without the j7 lift assembler."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_j7_symbol_prefix_mod_v1 import (
    assemble_symbol_prefix,BASE,BRANCHES,SOURCE8)
from direct_splitting_fourform330_theta12_j5_on_j6_gate_mod_v1 import (
    OFFSETS6_SOURCE,SOURCE7)
from direct_splitting_fourform330_theta12_j4_full_first_lift_j6_mod_v1 import CORRECTION7

IN=BASE/'theta12_j6_on_j7_gate_exact_v1.json'
OUT=BASE/'theta12_j6_on_j7_gate_independent_v1.json'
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
    assert exact['passed'] and len(exact['two_scalar_row_identities'])==2
    weights=[]
    for coordinate,item in zip((0,2),exact['two_scalar_row_identities']):
        assert item['scalar_coordinate']==coordinate
        w=[Fraction(0)]*4516
        for row,numerator,denominator in item['terms']:
            assert not w[row]
            w[row]=Fraction(numerator,denominator)
        weights.append(w)
    old,_,paths=assemble_symbol_prefix()
    assert len(old)==3856 and all(len(row)==1875 for row in old)
    response=[[sum(w[row]*old[row][col]
                   for row in range(3856) if w[row] and old[row][col])
               for col in range(1875)]+[Fraction(0)]*258 for w in weights]
    for target,rowstart,count in (('16',3856,136),('128',4128,194)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',7,1282+SOURCE7[branch]),
                    ('correction',7,1465+CORRECTION7[branch]),
                    ('correction',8,1875+CORRECTION8[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j7_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,weights,path,rowstart,colstart,count)
    scalar=[[Fraction(0)]*2133 for _ in range(4)]
    for k in (6,7,8):
        for _,branch in BRANCHES:
            start={6:823+OFFSETS6_SOURCE[branch],
                   7:1282+SOURCE7[branch],
                   8:1746+SOURCE8[branch]}[k]
            path=BASE/f'theta12_j6_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==6
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert len(values)==2
                for i,(re,im) in enumerate(values):
                    scalar[2*i][start+copy]=Fraction(*re)
                    scalar[2*i+1][start+copy]=Fraction(*im)
    assert not any(scalar[1]) and not any(scalar[3])
    for coordinate,i in enumerate((0,2)):
        assert response[coordinate]==scalar[i]
        assert any(scalar[i])
    report={'schema':'direct-splitting-fourform330-theta12-j6-on-j7-gate-independent-v1',
            'passed':True,'identity_count':2,'columns_replayed':2133,
            'all_columns_exact_equal':True,
            'identity_supports':[sum(bool(x) for x in w) for w in weights],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of two fixed-momentum strict-parent grade-six scalar identities. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identities':2,'columns':2133,
                      'supports':report['identity_supports']}))


if __name__=='__main__':main()
