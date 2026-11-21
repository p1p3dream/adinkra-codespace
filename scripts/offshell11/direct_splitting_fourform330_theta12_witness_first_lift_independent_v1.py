#!/usr/bin/env python3
"""Independent sectorwise dual replay of the theta12 fixed-witness obstruction."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIMARY=BASE/'theta12_witness_first_lift_j123_gate_v1.json'
OUT=BASE/'theta12_witness_first_lift_independent_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    primary=json.loads(PRIMARY.read_text())
    assert primary['passed'] and primary['correction_columns']==208
    assert primary['target_real_rows']==304 and primary['separator']
    labels=[tuple(x) for x in primary['target_row_labels']]
    dual=defaultdict(lambda:(Fraction(0),Fraction(0)))
    for i,pair in primary['separator']['rows']:
        j,target_type,copy,part=labels[i]
        real,imag=dual[j,target_type,copy]
        if part=='re':real+=q(pair)
        else:imag+=q(pair)
        dual[j,target_type,copy]=(real,imag)
    assert len(primary['separator']['rows'])==38
    paths={PRIMARY}
    checked=nonzero_columns=0
    for k,typ,branch,copy in map(tuple,primary['source_labels']):
        response=Fraction(0)
        for j in (k-1,k):
            if j not in (1,2,3):continue
            for target_type in ('16','128'):
                path=BASE/f'theta14_correction_k{k}_{branch}_j{j}_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.add(path)
                assert data['passed'] and data['source_radical_degree']==k
                assert data['branch']==branch and data['target_radical_degree']==j
                values=data['projected_d0_values_rational_pairs'][copy]
                for i,(re,im) in enumerate(values):
                    weight_re,weight_im=dual[j,target_type,i]
                    response+=weight_re*q(re)+weight_im*q(im)
        assert response==0,(k,branch,copy,response)
        checked+=1
    assert checked==208
    response=Fraction(0);nonzero_defect_coordinates=0
    for j in (1,2,3):
        for target_type in ('16','128'):
            rows=defaultdict(lambda:[Fraction(0),Fraction(0)])
            for branch in ('36','84p','84n','126'):
                path=BASE/f'theta12_witness_momentum_k{j}_{branch}_j{j}_{target_type}_v1.json'
                if not path.exists():continue
                data=json.loads(path.read_text());paths.add(path)
                assert data['passed']
                for i,(re,im) in enumerate(data['projected_defect_rational_pairs']):
                    rows[i][0]+=q(re);rows[i][1]+=q(im)
            for i,(re,im) in rows.items():
                nonzero_defect_coordinates+=bool(re or im)
                weight_re,weight_im=dual[j,target_type,i]
                response+=weight_re*re+weight_im*im
    assert response==q(primary['separator']['defect_response'])
    assert response==Fraction(54174874575360,794771)
    first_i=primary['separator']['rows'][0][0]
    mutation_delta=q(primary['separator']['rows'][0][1])
    assert mutation_delta
    receipt={'schema':'direct-splitting-fourform330-theta12-witness-first-lift-independent-v1',
             'passed':True,'source_columns_checked':checked,
             'dual_support':len(primary['separator']['rows']),
             'all_correction_dual_values_zero':True,
             'nonzero_defect_coordinates':nonzero_defect_coordinates,
             'defect_dual_response':[response.numerator,response.denominator],
             'single_defect_entry_plus_one_mutation_delta':[mutation_delta.numerator,
                                                             mutation_delta.denominator],
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in paths},
             'scope':'Independent sectorwise rational replay of the 38-row correction-annihilating dual on every 208 invariant theta14 correction channel and the fixed 33-term source momentum defect. Proves no first lift of this fixed source in the strict parent. Does not exclude all theta12 symbols.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'checked':checked,'response':str(response)}))


if __name__=='__main__':main()
