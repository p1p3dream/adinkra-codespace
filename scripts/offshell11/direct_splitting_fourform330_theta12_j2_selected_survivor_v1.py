#!/usr/bin/env python3
"""Exact necessary j2 scalar survivor of the previously closed j1 gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble,BASE

OUT=BASE/'theta12_j2_selected_survivor_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    joint,j1,paths,source,correction=assemble()
    target_path=BASE/'theta12_scalar_target_theta10_j2_basis_v1.json'
    target=json.loads(target_path.read_text())
    assert target['passed'] and target['coordinate_value']==[2,0]
    paths.append(target_path)
    source_index={key:i for i,key in enumerate(source)}
    scalar=[Fraction(0)]*457
    for k in (2,3,4):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j2_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['physical_pivot_value']==[2,0]
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert q(im)==0
                scalar[source_index[k,typ,branch,copy]]=q(re)/2
    pivots={}
    for row in joint:
        remaining={i:value for i,value in enumerate(row) if value}
        while remaining:
            lead=min(remaining);old=pivots.get(lead)
            if old is None:
                scale=remaining[lead]
                pivots[lead]={i:value/scale for i,value in remaining.items()}
                break
            factor=remaining[lead]
            for i,value in old.items():
                new=remaining.get(i,0)-factor*value
                if new:remaining[i]=new
                else:remaining.pop(i,None)
    assert len(pivots)==332
    residual={i:value for i,value in enumerate(scalar) if value}
    while residual and min(residual) in pivots:
        lead=min(residual);factor=residual[lead]
        for i,value in pivots[lead].items():
            new=residual.get(i,0)-factor*value
            if new:residual[i]=new
            else:residual.pop(i,None)
    assert residual and min(residual) not in pivots
    chosen=min(residual)
    vector=[Fraction(0)]*457
    vector[chosen]=1
    for lead in sorted(pivots,reverse=True):
        vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items() if i!=lead)
    assert all(sum(value*vector[i] for i,value in enumerate(row) if value)==0
               for row in joint)
    response=sum(value*vector[i] for i,value in enumerate(scalar) if value)
    assert response==residual[chosen] and response
    source_support=[[list(source[i]),[value.numerator,value.denominator]]
                    for i,value in enumerate(vector[:249]) if value]
    correction_support=[[list(correction[i]),[value.numerator,value.denominator]]
                        for i,value in enumerate(vector[249:]) if value]
    report={'schema':'direct-splitting-fourform330-theta12-j2-selected-survivor-v1',
            'passed':True,'joint_rank':332,'j2_scalar_augmented_rank':333,
            'chosen_free_column':chosen,'j2_scalar_response':[response.numerator,response.denominator],
            'source_support':source_support,'correction_support':correction_support,
            'all_696_selected_rows_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Necessary selected j0..3 symbol and j1..3 first-lift survivor only. The omitted j4 symbol/first-lift rows may kill it. No full p0 or first-lift existence.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'source_terms':len(source_support),
                      'correction_terms':len(correction_support),
                      'scalar':str(response),'free':chosen}))


def q(pair):return Fraction(*pair)


if __name__=='__main__':main()
