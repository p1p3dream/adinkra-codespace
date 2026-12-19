#!/usr/bin/env python3
"""Replay final scalar identities from individual blocks, not the full assembler."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import (
    assemble_gate,BASE,BRANCHES,OFFSETS)

IN=BASE/'theta12_j3_full_first_lift_j5_exact_v1.json'
OUT=BASE/'theta12_j3_full_first_lift_j5_independent_v1.json'
SOURCE6={'36':0,'84p':34,'84n':85,'126':136}
CORRECTION6={'36':0,'84p':50,'84n':119,'126':188}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed'] and len(exact['two_scalar_row_identities'])==2
    weights=[]
    for coordinate,item in enumerate(exact['two_scalar_row_identities']):
        assert item['scalar_coordinate']==coordinate
        w=[Fraction(0)]*2388
        for row,numerator,denominator in item['terms']:
            assert not w[row]
            w[row]=Fraction(numerator,denominator)
        weights.append(w)
    low,scalar,paths=assemble_gate()
    assert len(low)==1860 and all(len(row)==823 for row in low)
    response=[[sum(w[row]*low[row][col] for row in range(1860) if w[row] and low[row][col])
               for col in range(823)]+[Fraction(0)]*459 for w in weights]
    for target,symbol_start,first_start,count_symbol,count_lift in (
            ('16',748,1860,96,104),('128',940,2068,130,160)):
        for _,branch in BRANCHES:
            for mode,k,start in (('momentum',5,457+OFFSETS[branch]),
                                 ('correction',5,640+OFFSETS[branch]),
                                 ('correction',6,1024+CORRECTION6[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j5_{target}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['target_rows']==count_lift
                for copy,values in enumerate(data['projected_values_rational_pairs']):
                    for i,(re,im) in enumerate(values):
                        real,imag=Fraction(*re),Fraction(*im)
                        for coordinate,w in enumerate(weights):
                            response[coordinate][start+copy]+=(
                                w[first_start+2*i]*real+w[first_start+2*i+1]*imag)
            path=BASE/f'theta12_adjoint_k6_{branch}_j5_{target}.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                assert len(values)==count_symbol
                col=823+SOURCE6[branch]+copy
                for i,(re,im) in enumerate(values):
                    real,imag=Fraction(*re),Fraction(*im)
                    for coordinate,w in enumerate(weights):
                        response[coordinate][col]+=(
                            w[symbol_start+2*i]*real+w[symbol_start+2*i+1]*imag)
    expected=[row+[Fraction(0)]*459 for row in scalar]
    for coordinate in range(2):
        assert response[coordinate]==expected[coordinate]
        assert any(expected[coordinate])
    report={'schema':'direct-splitting-fourform330-theta12-j3-full-first-lift-j5-independent-v1',
            'passed':True,'identity_count':2,'columns_replayed':1282,
            'source_columns':633,'correction_columns':649,
            'all_columns_exact_equal':True,
            'identity_supports':[sum(bool(x) for x in w) for w in weights],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of the two fixed-momentum selected-gate identities. No universal irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identities':2,'columns':1282,'supports':report['identity_supports']}))


if __name__=='__main__':main()
