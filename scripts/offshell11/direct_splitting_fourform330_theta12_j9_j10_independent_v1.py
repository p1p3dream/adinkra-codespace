#!/usr/bin/env python3
"""Blockwise replay of the grade-nine scalar identity without the j10 assembler."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_full_first_lift_j9_mod_v1 import (
    assemble_j9,BASE,BRANCHES)

IN=BASE/'theta12_j9_j10_exact_v1.json'
OUT=BASE/'theta12_j9_j10_independent_v1.json'
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}
SOURCE10={'36':0,'84p':5,'84n':13,'126':21}
SOURCE11={'36':0,'84p':2,'84n':4,'126':6}
CORRECTION10={'36':0,'84p':24,'84n':56,'126':88}
CORRECTION11={'36':0,'84p':11,'84n':26,'126':41}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_block(response,weights,path,rowstart,colstart,count):
    data=json.loads(path.read_text())
    assert data['passed'] and data['target_rows']==count
    for copy,values in enumerate(data['projected_values_rational_pairs']):
        for i,(re,im) in enumerate(values):
            real,imag=Fraction(*re),Fraction(*im)
            response[colstart+copy]+=(weights[rowstart+2*i]*real+
                                      weights[rowstart+2*i+1]*imag)


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed']
    identity=exact['scalar_row_identity']
    assert identity['scalar_coordinate']==0
    weights=[Fraction(0)]*5988
    for row,numerator,denominator in identity['terms']:
        assert not weights[row]
        weights[row]=Fraction(numerator,denominator)
    old,_,paths=assemble_j9()
    assert len(old)==5752 and all(len(row)==2544 for row in old)
    response=[sum(weights[row]*old[row][col]
                  for row in range(5752) if weights[row] and old[row][col])
              for col in range(2544)]+[Fraction(0)]*66
    for target,rowstart,count in (('16',5752,8),('128',5768,10)):
        for _,branch in BRANCHES:
            for k,colstart in ((10,2394+SOURCE10[branch]),
                               (11,2544+SOURCE11[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j10_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,weights,path,rowstart,colstart,count)
    for target,rowstart,count in (('16',5788,44),('128',5876,56)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',10,2394+SOURCE10[branch]),
                    ('correction',10,2426+CORRECTION10[branch]),
                    ('correction',11,2553+CORRECTION11[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j10_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,weights,path,rowstart,colstart,count)
    scalar=[Fraction(0)]*2610;imag=[Fraction(0)]*2610
    for k,source in ((9,SOURCE9),(10,SOURCE10),(11,SOURCE11)):
        for _,branch in BRANCHES:
            colstart={9:2133,10:2394,11:2544}[k]+source[branch]
            path=BASE/f'theta12_j9_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==9
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                scalar[colstart+copy]=Fraction(*re)
                imag[colstart+copy]=Fraction(*im)
    assert not any(imag) and any(scalar)
    assert response==scalar
    report={'schema':'direct-splitting-fourform330-theta12-j9-j10-independent-v1',
            'passed':True,'identity_count':1,'columns_replayed':2610,
            'all_columns_exact_equal':True,'identity_support':sum(bool(x) for x in weights),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of one fixed-momentum strict-parent grade-nine scalar identity. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'columns':2610,
                      'support':report['identity_support']}))


if __name__=='__main__':main()
