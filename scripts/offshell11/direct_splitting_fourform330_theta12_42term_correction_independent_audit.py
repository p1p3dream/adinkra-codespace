#!/usr/bin/env python3
"""Independent exact j0..2 correction equation for the j1-scalar theta-ten line."""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j012_42term_correction_independent_audit.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def q(pair):return Fraction(pair[0],pair[1])

def main():
    primary_path=BASE/'theta12_j012_42term_correction_solution.json'
    leading_path=BASE/'theta10_scalar_j01_rowspace.json'
    pre10_path=BASE/'theta10_lift_preflight.json'
    pre12_path=BASE/'theta12_lift_preflight.json'
    old_path=BASE/'theta12_necessary_j012_independent_audit.json'
    primary,leading,pre10,pre12,old=[json.loads(p.read_text()) for p in
                                     (primary_path,leading_path,pre10_path,pre12_path,old_path)]
    assert all(r['passed'] for r in (primary,leading,pre10,pre12,old))
    assert old['exact_image_rank']==77 and old['target_real_rows']==160
    paths={str(p.relative_to(ROOT)):sha(p) for p in
           (primary_path,leading_path,pre10_path,pre12_path,old_path)}
    labels=[];blocks={}
    for j in range(3):
        for typ in ('16','128'):
            n=pre12['theta11_target_by_radical_degree'][j][typ]
            if not n:continue
            path=BASE/f'theta11_pair_j{j}_{typ}.json'
            pair=json.loads(path.read_text())
            assert pair['passed']
            count=pair['paired_invariant_target_dimension']
            blocks[j,typ]=(len(labels),count)
            labels.extend([j,typ,i,part] for i in range(count) for part in ('re','im'))
            paths[str(path.relative_to(ROOT))]=sha(path)
    assert len(labels)==160
    # Assemble complete 120-column correction matrix from original adjoint receipts.
    columns={};source_labels=[]
    for k in range(4):
        for typ,branch in BRANCHES:
            n=pre12['theta12_source_by_radical_degree'][k][typ]
            if not n:continue
            arr=[[Fraction(0)]*160 for _ in range(n)]
            for (j,target),(start,count) in blocks.items():
                if k not in (j,j+1):continue
                path=BASE/f'theta12_adjoint_k{k}_{branch}_j{j}_{target}.json'
                data=json.loads(path.read_text())
                assert data['copies']==list(range(n))
                paths[str(path.relative_to(ROOT))]=sha(path)
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    assert len(values)==count
                    for i,(re,im) in enumerate(values):
                        arr[copy][start+2*i]=q(re)
                        arr[copy][start+2*i+1]=q(im)
            for copy,row in enumerate(arr):
                label=(k,typ,branch,copy)
                source_labels.append(label)
                columns[label]=row
    assert len(source_labels)==120
    correction={tuple(label):q(value) for label,value in primary['correction_support']}
    assert len(correction)==29 and set(correction)<=set(columns)
    # Direct momentum pullback of the 42-term p0 symbol through all k=j sectors.
    leading_witness={tuple(leading['source_labels'][i]):Fraction(num,den)
                     for i,num,den in leading['scalar_j1_normalized_kernel_witness']['support']}
    assert len(leading_witness)==42
    defect=[Fraction(0)]*160
    for (j,target),(start,count) in blocks.items():
        k=j
        for typ,branch in BRANCHES:
            copies=[copy for kk,ll,bb,copy in leading_witness if (kk,ll,bb)==(k,typ,branch)]
            if not copies:continue
            path=BASE/f'theta10_momentum_pullback_k{k}_{branch}_j{j}_{target}.json'
            data=json.loads(path.read_text())
            paths[str(path.relative_to(ROOT))]=sha(path)
            for copy in copies:
                scale=leading_witness[k,typ,branch,copy]
                values=data['projected_momentum_values_rational_pairs'][copy]
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    defect[start+2*i]+=scale*q(re)
                    defect[start+2*i+1]+=scale*q(im)
    assert defect==[q(x) for x in primary['momentum_defect']]
    residual=list(defect)
    for label,coefficient in correction.items():
        col=columns[label]
        for i,value in enumerate(col):
            residual[i]+=coefficient*value
    assert all(x==0 for x in residual)
    mutant=next(label for label in correction if any(columns[label]))
    assert any(columns[mutant][i] for i in range(160))
    report={'schema':'direct-splitting-fourform330-theta12-j012-42term-correction-independent-audit-v1',
            'passed':True,'leading_terms':42,'correction_terms':29,
            'correction_source_columns':120,'target_real_rows':160,
            'reassembled_momentum_defect_equal':True,'all160_residual_zero':True,
            'one_coefficient_plus_one_mutation_nonzero':True,
            'input_sha256':paths,
            'scope':'Exact cancellation of complete necessary theta11 j0..2 invariant momentum defect by one theta12 correction. The leading k3 defect, induced j3 correction spill, other target grades and full regular lift remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(correction),len(residual))

if __name__=='__main__':main()
