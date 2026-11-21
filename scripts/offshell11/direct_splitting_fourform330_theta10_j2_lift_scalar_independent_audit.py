#!/usr/bin/env python3
"""Independent two-witness j2 scalar audit on the first-lift necessary kernel."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_j2_lift_scalar_independent_audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()
def q(x):return Fraction(x[0],x[1])

def main():
    paths=[BASE/'theta10_j2_lift_scalar.json',
           BASE/'theta10_full_j0123_lift_kernel_independent_audit.json',
           BASE/'theta12_necessary_j012_rank.json',
           BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json',
           BASE/'theta10_scalar_target_all17_physical_pivots.json']
    prod,prior,low,joint,target=[json.loads(p.read_text()) for p in paths]
    assert all(d['passed'] for d in (prod,prior,low,joint,target))
    assert prior['p0_kernel_dimension']==53 and prior['momentum_relations']==50
    assert joint['rank']==185 and prior['combined_rank']==188
    low_index={tuple(label):r for r,label in enumerate(low['target_row_labels'])}
    assert len(low_index)==160
    source_labels=[tuple(x) for x in prod['independent_j2_witnesses'][0]['leading_source_support']]
    assert len(prod['independent_j2_witnesses'])==2
    # All j2 imaginary scalar coordinates vanish on the complete 650-label
    # source family, not just on the two selected witnesses.
    scalar={}
    for k in (2,3,4):
        for branch in ('36','84p','84n','126'):
            p=BASE/f'theta10_scalar_all_j2_k{k}_{branch}.json'
            if not p.exists():continue
            d=json.loads(p.read_text());paths.append(p)
            ext='84' if branch.startswith('84') else branch
            for local,copy in enumerate(d['copies']):
                vals=d['scalar_coordinate_values_rational_pairs'][local]
                assert len(vals)==2 and all(q(im)==0 for re,im in vals)
                scalar[k,ext,branch,copy]=[q(re) for re,im in vals]
    assert len(scalar)>0
    scalar_values=[];records=[]
    for witness in prod['independent_j2_witnesses']:
        lead={tuple(label):q(value) for label,value in witness['leading_source_support']}
        corr={tuple(label):q(value) for label,value in witness['correction_support']}
        assert len(lead)==77 and len(corr)==68
        output=[Fraction(0)]*392
        p0_blocks={}
        for (k,ext,branch,copy),weight in lead.items():
            for typ in ('16','128'):
                p=BASE/f'theta10_momentum_pullback_k{k}_{branch}_j{k}_{typ}.json'
                if p.exists():
                    d=json.loads(p.read_text());paths.append(p)
                    for t,(re,im) in enumerate(d['projected_momentum_values_rational_pairs'][copy]):
                        if k<3:
                            output[low_index[k,typ,t,'re']]+=weight*q(re)
                            output[low_index[k,typ,t,'im']]+=weight*q(im)
                        elif k==3:
                            offset=0 if typ=='16' else 48
                            output[160+2*(offset+t)]+=weight*q(re)
                            output[160+2*(offset+t)+1]+=weight*q(im)
                for j in (k-1,k):
                    if not 0<=j<=9:continue
                    p=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{typ}.json'
                    d=json.loads(p.read_text());paths.append(p)
                    key=(j,typ)
                    vals=p0_blocks.setdefault(key,[[Fraction(0),Fraction(0)]
                                                  for _ in range(len(d['projected_d0_values_rational_pairs'][copy]))])
                    for t,(re,im) in enumerate(d['projected_d0_values_rational_pairs'][copy]):
                        vals[t][0]+=weight*q(re);vals[t][1]+=weight*q(im)
        assert all(all(a==0 and b==0 for a,b in vals) for vals in p0_blocks.values())
        for (k,ext,branch,copy),weight in corr.items():
            c=joint['source_labels'].index([k,ext,branch,copy])
            for r,row in enumerate(low['matrix_rows']):
                if c<120 and row[c][0]:output[r]+=weight*q(row[c])
            if k>=3:
                for typ,offset in (('16',0),('128',48)):
                    p=BASE/f'theta12_adjoint_k{k}_{branch}_j3_{typ}.json'
                    d=json.loads(p.read_text());paths.append(p)
                    for t,(re,im) in enumerate(d['projected_d0_values_rational_pairs'][copy]):
                        output[160+2*(offset+t)]+=weight*q(re)
                        output[160+2*(offset+t)+1]+=weight*q(im)
        assert all(v==0 for v in output)
        vals=[sum(weight*scalar.get(label,[Fraction(0),Fraction(0)])[i]
                  for label,weight in lead.items()) for i in range(2)]
        assert [[v.numerator,v.denominator] for v in (vals[0],Fraction(0),vals[1],Fraction(0))]==witness['scalar_j2_values']
        scalar_values.append(vals)
        records.append({'leading_terms':len(lead),'correction_terms':len(corr),
                        'p0_blocks_checked':len(p0_blocks),'j0123_rows_zero':392,
                        'scalar_j2_real':[[v.numerator,v.denominator] for v in vals]})
    det=scalar_values[0][0]*scalar_values[1][1]-scalar_values[1][0]*scalar_values[0][1]
    assert [det.numerator,det.denominator]==prod['j2_two_witness_determinant']
    receipt={'schema':'direct-splitting-fourform330-theta10-j2-lift-scalar-independent-audit-v1',
             'passed':True,'witnesses':records,'determinant':[det.numerator,det.denominator],
             'all_j2_imaginary_scalar_source_columns_zero':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
             'scope':'Two explicit theta10 p0-symbol and theta12 j0..3 first-lift necessary solutions have independent j2 scalar coordinates. Exact lower bound rank2, upper bound target multiplicity2; no full first lift or other scalar grades claimed.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
