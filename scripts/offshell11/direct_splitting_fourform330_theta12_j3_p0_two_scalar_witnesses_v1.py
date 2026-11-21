#!/usr/bin/env python3
"""Exact full p0 theta12 j3 scalar witnesses supported through source grade five."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    assemble_exact,BRANCHES,OFFSETS,BASE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble

OUT=BASE/'theta12_j3_p0_two_scalar_witnesses_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    joint,_,paths=assemble_exact()
    _,_,_,old_source,_=assemble()
    source=list(old_source)
    for k in (5,):
        for typ,branch in BRANCHES:
            count={'36':34,'84':47,'126':55}[typ]
            source.extend((k,typ,branch,copy) for copy in range(count))
    assert len(source)==432
    index={key:i for i,key in enumerate(source)}
    rows=[row[:249]+row[457:640] for row in [*joint[:392],*joint[696:1052]]]
    assert len(rows)==748
    j5=[[Fraction(0)]*432 for _ in range(452)]
    for typ,branch in BRANCHES:
        for target_type,start,count in (('16',0,96),('128',192,130)):
            path=BASE/f'theta12_adjoint_k5_{branch}_j5_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=index[5,typ,branch,copy]
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    j5[start+2*i][col]=Fraction(*re)
                    j5[start+2*i+1][col]=Fraction(*im)
    rows+=j5
    scalar=[[Fraction(0)]*432 for _ in range(2)]
    target_path=BASE/'theta12_scalar_target_theta10_j3_basis_v1.json'
    target=json.loads(target_path.read_text());paths.append(target_path)
    assert target['passed'] and target['invariant_dimension']==2
    for k in (3,4,5):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j3_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                col=index[k,typ,branch,copy]
                for coordinate,(re,im) in enumerate(values):
                    assert Fraction(*im)==0
                    scalar[coordinate][col]=Fraction(*re)
    pivots={}
    for row in rows:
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
    assert len(pivots)==424
    free=[i for i in range(432) if i not in pivots]
    assert len(free)==8
    basis=[];responses=[]
    for chosen in free:
        vector=[Fraction(0)]*432;vector[chosen]=1
        for lead in sorted(pivots,reverse=True):
            vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items() if i!=lead)
        assert all(sum(value*vector[i] for i,value in enumerate(row) if value)==0
                   for row in rows)
        basis.append(vector)
        responses.append([sum(value*vector[i] for i,value in enumerate(s) if value)
                          for s in scalar])
    pair=next((i,j) for i in range(8) for j in range(i+1,8)
              if responses[i][0]*responses[j][1]-responses[i][1]*responses[j][0])
    determinant=responses[pair[0]][0]*responses[pair[1]][1]-\
                responses[pair[0]][1]*responses[pair[1]][0]
    witnesses=[]
    for index_basis in pair:
        vector=basis[index_basis]
        witnesses.append({'free_column':free[index_basis],
                          'source_support':[[list(source[i]),[value.numerator,value.denominator]]
                                            for i,value in enumerate(vector) if value],
                          'scalar_coordinates':[[value.numerator,value.denominator]
                                                for value in responses[index_basis]]})
    report={'schema':'direct-splitting-fourform330-theta12-j3-p0-two-scalar-witnesses-v1',
            'passed':True,'source_columns':432,'theta11_real_rows_checked':1200,
            'exact_symbol_rank':424,'symbol_kernel_dimension':8,
            'scalar_rank_on_kernel':2,'free_columns':free,
            'all_eight_kernel_vectors_full_row_verified':True,
            'two_independent_scalar_witnesses':witnesses,
            'two_witness_scalar_determinant':[determinant.numerator,determinant.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Two exact full p=0 scalar-positive theta12 symbols with source radical grade at most five. The theta14 first momentum correction remains open; no full lift or off-shell claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':424,'kernel':8,
                      'witness_supports':[len(x['source_support']) for x in witnesses],
                      'scalar_determinant':str(determinant)}))


if __name__=='__main__':main()
