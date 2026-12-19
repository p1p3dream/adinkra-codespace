#!/usr/bin/env python3
"""Exact complete-correction necessary first-lift gate for the theta12 witness."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_witness_first_lift_j123_gate_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    pre_path=BASE/'theta12_character_preflight_v1.json'
    witness_path=BASE/'theta12_j1_p0_witness_independent_v1.json'
    pre,witness=[json.loads(path.read_text()) for path in (pre_path,witness_path)]
    assert pre['passed'] and witness['passed']
    paths=[pre_path,witness_path]
    target=[];blocks={}
    for j in (1,2,3):
        for typ in ('16','128'):
            path=BASE/f'theta13_first_lift_pair_j{j}_{typ}_v1.json'
            data=json.loads(path.read_text())
            assert data['passed']
            count=data['paired_invariant_target_dimension']
            blocks[j,typ]=(len(target),count)
            target.extend((j,typ,i,part) for i in range(count) for part in ('re','im'))
            paths.append(path)
    assert len(target)==304
    columns={};sources=[]
    for k in (1,2,3,4):
        for typ,branch in BRANCHES:
            count=pre['radical_graded_counts']['theta14_correction_source'][k][typ]
            if not count:continue
            for copy in range(count):
                key=(k,typ,branch,copy)
                sources.append(key)
                columns[key]=[Fraction(0)]*304
            for j in (k-1,k):
                if j not in (1,2,3):continue
                for target_type in ('16','128'):
                    path=BASE/f'theta14_correction_k{k}_{branch}_j{j}_{target_type}_v1.json'
                    data=json.loads(path.read_text())
                    start,rows=blocks[j,target_type]
                    assert data['passed'] and data['copies']==list(range(count))
                    for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                        assert len(values)==rows
                        for i,(re,im) in enumerate(values):
                            columns[k,typ,branch,copy][start+2*i]=q(re)
                            columns[k,typ,branch,copy][start+2*i+1]=q(im)
                    paths.append(path)
    assert len(sources)==208
    defect=[Fraction(0)]*304
    for j in (1,2,3):
        for typ,branch in BRANCHES:
            source_path=BASE/f'theta12_witness_momentum_k{j}_{branch}_j{j}_16_v1.json'
            if not source_path.exists():continue
            for target_type in ('16','128'):
                path=BASE/f'theta12_witness_momentum_k{j}_{branch}_j{j}_{target_type}_v1.json'
                data=json.loads(path.read_text())
                assert data['passed']
                start,rows=blocks[j,target_type]
                assert len(data['projected_defect_rational_pairs'])==rows
                for i,(re,im) in enumerate(data['projected_defect_rational_pairs']):
                    defect[start+2*i]+=q(re)
                    defect[start+2*i+1]+=q(im)
                paths.append(path)
    assert any(defect)
    # Row elimination records each dependency as an exact target dual.
    pivots={};separator=None;zero_duals=0
    for rowid in range(304):
        remaining={col:value for col,value in enumerate(columns[key][rowid] for key in sources)
                   if value}
        expression={rowid:Fraction(1)}
        while remaining:
            lead=min(remaining);entry=pivots.get(lead)
            if entry is None:
                scale=remaining[lead]
                pivots[lead]=({col:value/scale for col,value in remaining.items()},
                              {i:value/scale for i,value in expression.items()})
                break
            old,owner=entry;scale=remaining[lead]
            for col,value in old.items():
                new=remaining.get(col,0)-scale*value
                if new:remaining[col]=new
                else:remaining.pop(col,None)
            for i,value in owner.items():
                new=expression.get(i,0)-scale*value
                if new:expression[i]=new
                else:expression.pop(i,None)
        else:
            zero_duals+=1
            response=sum(value*defect[i] for i,value in expression.items())
            if response and separator is None:
                assert all(sum(value*columns[key][i] for i,value in expression.items())==0
                           for key in sources)
                separator={'rows':[[i,[value.numerator,value.denominator]]
                                   for i,value in sorted(expression.items())],
                           'defect_response':[response.numerator,response.denominator]}
    rank=len(pivots)
    assert rank+zero_duals==304
    report={'schema':'direct-splitting-fourform330-theta12-witness-first-lift-j123-gate-v1',
            'passed':True,'correction_columns':len(sources),'target_complex_coordinates':152,
            'target_real_rows':len(target),'correction_rank':rank,
            'defect_nonzero_rows':sum(bool(x) for x in defect),
            'augmented_rank':rank+int(separator is not None),
            'separator':separator,'source_labels':[list(key) for key in sources],
            'target_row_labels':[list(key) for key in target],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Complete invariant theta14 correction family reaching selected theta13 j1..3 targets. A nonzero separator excludes this fixed 33-term theta12 source first lift; a zero separator is only a necessary selected gate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':rank,'augmented':report['augmented_rank'],
                      'separator_terms':len(separator['rows']) if separator else 0,
                      'response':separator['defect_response'] if separator else None}))


if __name__=='__main__':main()
