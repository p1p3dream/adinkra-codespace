#!/usr/bin/env python3
"""Independent complete k0..4 / j0..3 correction matrix and dual audit."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_theta10_full_character_independent_audit import SOURCES,TARGETS,convolution,multiplicity
from direct_splitting_fourform330_theta12_necessary_independent_audit import column_rank

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j0123_42term_joint_independent_audit.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(pair[0],pair[1])

def main():
    producer_path=BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json'
    old_path=BASE/'theta12_necessary_j012_rank.json'
    old_audit_path=BASE/'theta12_necessary_j012_independent_audit.json'
    lead_path=BASE/'theta10_scalar_j01_rowspace.json'
    pre_path=BASE/'theta12_lift_preflight.json'
    prod,old,old_audit,lead,pre=[json.loads(p.read_text()) for p in
        (producer_path,old_path,old_audit_path,lead_path,pre_path)]
    assert all(x['passed'] for x in (prod,old,old_audit,lead,pre))
    paths=[producer_path,old_path,old_audit_path,lead_path,pre_path]
    weights=[tuple(spin.sw(i)) for i in range(16)]
    exterior=[Counter(tuple(sum(weights[i][axis] for i in word) for axis in range(4))
                      for word in itertools.combinations(range(16),k)) for k in range(13)]
    src=convolution(exterior[4],exterior[8])
    counts={label:multiplicity(src,weight) for label,weight in SOURCES.items()}
    assert counts=={'36':22,'84':32,'126':43}
    tar=convolution(exterior[3],exterior[8])
    target_counts={label:multiplicity(tar,weight) for label,weight in TARGETS.items()}
    assert target_counts=={'16':12,'128':34}
    assert 4*12+2*34==116 and 22+2*32+43==129
    blocks={};labels=[]
    for j in range(3):
        for typ in ('16','128'):
            n=pre['theta11_target_by_radical_degree'][j][typ]
            if not n:continue
            pair_path=BASE/f'theta11_pair_j{j}_{typ}.json'
            pair=json.loads(pair_path.read_text())
            blocks[j,typ]=(len(labels),pair['paired_invariant_target_dimension'])
            labels.extend((j,typ,i,comp) for i in range(pair['paired_invariant_target_dimension'])
                          for comp in ('re','im'))
            paths.append(pair_path)
    assert len(labels)==160 and [list(x) for x in labels]==old['target_row_labels']
    for typ,count in (('16',48),('128',68)):
        pair_path=BASE/f'theta11_pair_j3_{typ}.json'
        pair=json.loads(pair_path.read_text())
        assert pair['paired_invariant_target_dimension']==count
        blocks[3,typ]=(len(labels),count)
        labels.extend((3,typ,i,comp) for i in range(count) for comp in ('re','im'))
        paths.append(pair_path)
    assert len(labels)==392
    # The j0..2 rows were independently reconstructed in old_audit; append
    # fresh j3 adjoint coordinates to every old source column.
    old_columns=[[q(row[col]) for row in old['matrix_rows']]
                 for col in range(len(old['source_labels']))]
    assert len(old_columns)==120 and all(len(x)==160 for x in old_columns)
    columns={}
    for label,col in zip(old['source_labels'],old_columns):
        columns[tuple(label)]=col+[Fraction(0)]*232
    for k in (3,4):
        for typ,branch in BRANCHES:
            n=pre['theta12_source_by_radical_degree'][k][typ]
            if not n:continue
            if k==4:
                highest_path=BASE/f'theta12_source_highest_fast_k4_{typ}.json'
                highest=json.loads(highest_path.read_text())
                assert highest['passed'] and highest['multiplicity']==n
                assert highest['weight_columns']-highest['rank']==n
                paths.append(highest_path)
                for copy in range(n):columns[k,typ,branch,copy]=[Fraction(0)]*392
            for target in ('16','128'):
                path=BASE/f'theta12_adjoint_k{k}_{branch}_j3_{target}.json'
                data=json.loads(path.read_text())
                assert data['passed'] and data['copies']==list(range(n))
                start,count=blocks[3,target]
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    assert len(values)==count
                    col=columns[k,typ,branch,copy]
                    for i,(re,im) in enumerate(values):
                        col[start+2*i]=q(re);col[start+2*i+1]=q(im)
                paths.append(path)
    assert len(columns)==249
    assert [list(label) for label in columns]==prod['source_labels']
    # Pull back all 42 leading terms against momentum target j0..3.
    source={tuple(lead['source_labels'][i]):Fraction(num,den)
            for i,num,den in lead['scalar_j1_normalized_kernel_witness']['support']}
    assert len(source)==42
    defect=[Fraction(0)]*392
    for (j,target),(start,count) in blocks.items():
        for typ,branch in BRANCHES:
            copies=[copy for k,ll,bb,copy in source if (k,ll,bb)==(j,typ,branch)]
            if not copies:continue
            path=BASE/f'theta10_momentum_pullback_k{j}_{branch}_j{j}_{target}.json'
            data=json.loads(path.read_text())
            for copy in copies:
                scale=source[j,typ,branch,copy]
                for i,(re,im) in enumerate(data['projected_momentum_values_rational_pairs'][copy]):
                    defect[start+2*i]+=scale*q(re)
                    defect[start+2*i+1]+=scale*q(im)
            paths.append(path)
    assert [[i,[x.numerator,x.denominator]] for i,x in enumerate(defect) if x]==prod['defect_nonzero_rows']
    dual={i:q(value) for i,value in prod['separator']['rows']}
    assert len(dual)==54 and all(0<=i<392 for i in dual)
    assert all(sum(dual[i]*col[i] for i in dual)==0 for col in columns.values())
    response=sum(dual[i]*defect[i] for i in dual)
    assert response==q(prod['separator']['defect_response'])==Fraction(-12372052,1164371)
    rank=column_rank(list(columns.values()))
    augmented=column_rank([*columns.values(),defect])
    assert (rank,augmented)==(185,186)
    first=next(iter(dual));mutation=dual[first]
    assert mutation
    receipt={'schema':'direct-splitting-fourform330-theta12-j0123-joint-independent-audit-v1',
             'passed':True,'source_channels':249,'target_complex_coordinates':196,
             'source_k4_branch_counts':{'36':22,'84p':32,'84n':32,'126':43},
             'target_j3_counts':{'type16':48,'type128':68},
             'exact_rank':rank,'augmented_rank':augmented,
             'separator_terms':len(dual),'separator_response':[response.numerator,response.denominator],
             'one_entry_mutation_nonzero':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
             'scope':'Complete k0..4 source and j0..3 necessary invariant correction matrix for displayed 42-term theta10 source; exact separator excludes a regular theta12 first lift of that fixed leading vector. Higher correction k5..12 can only reach j>=4 by radical degree, so cannot repair j0..3. No all-theta10 or off-shell no-go.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),rank,augmented)

if __name__=='__main__':main()
