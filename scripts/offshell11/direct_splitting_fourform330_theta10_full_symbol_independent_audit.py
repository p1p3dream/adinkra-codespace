#!/usr/bin/env python3
"""Independent exact θ10 invariant projected-symbol and scalar witness join."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIMARY=BASE/'theta10_full_symbol_rank.json'
PRE=BASE/'theta10_lift_preflight.json'
OUT=BASE/'theta10_full_symbol_independent_audit.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def paired_path(j,typ):
    if j==3 and typ=='128':return BASE/'theta9_pair_j3_128.json'
    if 3<=j<=5:return BASE/f'theta9_pair_j{j}_{typ}_sector_v2.json'
    return BASE/f'theta9_target_pair_j{j}_{typ}_low.json'


def rank(rows):
    pivots={}
    for old in rows:
        row={i:Fraction(v) for i,v in old.items() if v}
        while row:
            lead=min(row)
            base=pivots.get(lead)
            if base is None:
                scale=row[lead]
                pivots[lead]={i:v/scale for i,v in row.items()}
                break
            scale=row[lead]
            for i,v in base.items():
                value=row.get(i,0)-scale*v
                if value:row[i]=value
                else:row.pop(i,None)
    return len(pivots)


def main():
    primary=json.loads(PRIMARY.read_text());pre=json.loads(PRE.read_text())
    assert primary['passed'] and pre['passed']
    counts=pre['theta10_source_by_radical_degree']
    source=[];sources=[];hashes={str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,PRE)}
    for k in range(11):
        for typ in ('36','84','126'):
            for branch in ((typ,) if typ!='84' else ('84p','84n')):
                n=counts[k][typ]
                path=BASE/f'theta10_source_highest_fast_k{k}_{typ}.json'
                if not path.exists():path=BASE/f'theta10_source_highest_k{k}_{typ}.json'
                data=json.loads(path.read_text())
                assert data['passed'] and data['multiplicity']==n
                hashes[str(path.relative_to(ROOT))]=sha(path)
                for copy in range(n):source.append((k,typ,branch,copy))
    assert len(source)==650 and [list(x) for x in source]==primary['source_labels']
    source_index={label:i for i,label in enumerate(source)}
    rows=[];labels=[]
    for j in range(10):
        for typ in ('16','128'):
            path=paired_path(j,typ); pair=json.loads(path.read_text())
            assert pair['passed']
            hashes[str(path.relative_to(ROOT))]=sha(path)
            d=pair['paired_invariant_target_dimension']
            block=[[defaultdict(Fraction),defaultdict(Fraction)] for _ in range(d)]
            for k in (j,j+1):
                for external in ('36','84','126'):
                    for branch in ((external,) if external!='84' else ('84p','84n')):
                        n=counts[k][external]
                        if not n:continue
                        apath=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{typ}.json'
                        adj=json.loads(apath.read_text())
                        assert adj['passed'] and adj['copies']==list(range(n))
                        hashes[str(apath.relative_to(ROOT))]=sha(apath)
                        for copy,values in enumerate(adj['projected_d0_values_rational_pairs']):
                            assert len(values)==d
                            col=source_index[k,external,branch,copy]
                            for t,(real,imag) in enumerate(values):
                                x=Fraction(*real);y=Fraction(*imag)
                                if x:block[t][0][col]=x
                                if y:block[t][1][col]=y
            for t,pairrows in enumerate(block):
                for component,row in enumerate(pairrows):
                    rows.append(dict(row));labels.append([j,typ,t,component])
    assert len(rows)==1320 and labels==primary['target_row_labels']
    scalar={}
    for k in range(3):
        for external in ('36','84','126'):
            for branch in ((external,) if external!='84' else ('84p','84n')):
                n=counts[k][external]
                if not n:continue
                path=BASE/f'theta10_leading_scalar_j0_adjoint_k{k}_{branch}.json'
                adj=json.loads(path.read_text())
                assert adj['passed'] and adj['copies']==list(range(n))
                hashes[str(path.relative_to(ROOT))]=sha(path)
                for copy,values in enumerate(adj['scalar_coordinate_values_rational_pairs']):
                    assert len(values)==1 and Fraction(*values[0][1])==0
                    value=Fraction(*values[0][0])
                    if value:scalar[source_index[k,external,branch,copy]]=value
    assert sorted((i,str(v)) for i,v in scalar.items())==[tuple(x) for x in primary['scalar_nonzero_columns']]
    support={i:Fraction(n,d) for i,n,d in primary['scalar_normalized_kernel_witness']['support']}
    assert len(support)==19
    for row in rows:assert sum(row.get(i,0)*x for i,x in support.items())==0
    assert sum(scalar.get(i,0)*x for i,x in support.items())==1
    # A one-entry mutation in a nonzero symbol row detects the witness.
    mutation=next((r,i,v,support[i]) for r,row in enumerate(rows)
                  for i,v in row.items() if i in support and support[i])
    assert mutation[2]*mutation[3]
    exact=rank(rows)
    augmented=rank([*rows,scalar])
    assert (exact,augmented)==(597,598)
    report={'schema':'direct-splitting-fourform330-theta10-full-symbol-independent-audit-v1',
            'passed':True,'source_columns':650,'target_real_rows':1320,
            'exact_projected_symbol_rank':exact,'exact_augmented_scalar_rank':augmented,
            'witness_support':19,'witness_all_projected_rows_zero':True,
            'witness_scalar_j0':1,'one_symbol_entry_mutation':{'row':mutation[0],'column':mutation[1],
                                                                'nonzero_delta':str(mutation[2]*mutation[3])},
            'scope':'Complete Spin9-invariant projected p=0 theta10 symbol matrix and one radical-zero scalar coordinate. Other scalar coordinates, full physical P320 derivative, momentum lifts, C_sigma and Fhat are not proved by this receipt.',
            'input_sha256':hashes}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
