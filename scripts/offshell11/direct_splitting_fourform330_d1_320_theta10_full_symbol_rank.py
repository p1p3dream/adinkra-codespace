#!/usr/bin/env python3
"""Exact necessary complete j0..9 symbol rank and radical-zero scalar rowspace."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=json.loads((BASE/'theta10_lift_preflight.json').read_text())


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def branches(k):
    for label in ('36','84','126'):
        for branch in (('84p','84n') if label=='84' else (label,)):
            path=BASE/f'theta10_source_highest_fast_k{k}_{label}.json'
            if not path.exists():path=BASE/f'theta10_source_highest_k{k}_{label}.json'
            if not path.exists():raise AssertionError(('source missing',k,label))
            yield label,branch,PRE['theta10_source_by_radical_degree'][k][label],path


def frac(pair):return Fraction(*pair)


def echelon(rows):
    pivots={}
    for row in rows:
        work=list(row)
        while True:
            pivot=next((i for i,x in enumerate(work) if x),None)
            if pivot is None:break
            if pivot in pivots:
                q=work[pivot]
                basis=pivots[pivot]
                for i in range(pivot,len(work)):
                    work[i]-=q*basis[i]
            else:
                q=work[pivot]
                pivots[pivot]=[x/q for x in work]
                break
    return pivots


def scalar_normalized_kernel_witness(rows,scalar,pivots):
    """Return x with d0*x=0 and scalar*x=1, if selected scalar survives."""
    reduced=list(scalar)
    for pivot in sorted(pivots):
        q=reduced[pivot]
        if q:
            basis=pivots[pivot]
            for i in range(pivot,len(reduced)):
                reduced[i]-=q*basis[i]
    free=next((i for i,x in enumerate(reduced) if x),None)
    if free is None:return None
    if free in pivots:raise AssertionError('reduction pivot')
    vector=[Fraction(0) for _ in scalar]
    vector[free]=1/reduced[free]
    for pivot in sorted(pivots,reverse=True):
        vector[pivot]=-sum(pivots[pivot][i]*vector[i]
                           for i in range(pivot+1,len(vector)))
    if any(sum(a*b for a,b in zip(row,vector)) for row in rows):
        raise AssertionError('kernel witness symbol residual')
    if sum(a*b for a,b in zip(scalar,vector))!=1:
        raise AssertionError('kernel witness scalar normalization')
    return {'free_column':free,
            'support':[[i,x.numerator,x.denominator]
                       for i,x in enumerate(vector) if x],
            'symbol_rows_checked':len(rows),'scalar_value':[1,1]}


def main():
    sources=[];paths=[]
    for k in range(11):
        for label,branch,count,path in branches(k):
            paths.append(path)
            sources.extend((k,label,branch,copy) for copy in range(count))
    index={key:i for i,key in enumerate(sources)}
    rows=[];row_labels=[]
    for j in range(10):
        for target_label in ('16','128'):
            pair_path=(BASE/f'theta9_target_pair_j{j}_{target_label}_low.json' if j<3 or j>5
                       else BASE/f'theta9_pair_j{j}_{target_label}_sector_v2.json')
            if not pair_path.exists() and (j,target_label)==(3,'128'):
                pair_path=BASE/'theta9_pair_j3_128.json'
            target=json.loads(pair_path.read_text())
            if not target['passed'] or not target['exterior_pivot_minor_diagonal_product']:
                raise AssertionError('target coordinate pairing')
            paths.append(pair_path)
            dim=target['paired_invariant_target_dimension']
            block=[[[Fraction(0),Fraction(0)] for _ in sources] for _ in range(dim)]
            for k in range(11):
                if k not in (j,j+1):continue
                for label,branch,count,_ in branches(k):
                    if count==0:continue
                    path=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{target_label}.json'
                    data=json.loads(path.read_text())
                    paths.append(path)
                    if data['copies']!=list(range(count)):raise AssertionError('copy completeness')
                    for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                        if len(values)!=dim:raise AssertionError('target dimension')
                        source=index[(k,label,branch,copy)]
                        for t,pair in enumerate(values):block[t][source]=[frac(x) for x in pair]
            for t,pairs in enumerate(block):
                for component in range(2):
                    rows.append([x[component] for x in pairs])
                    row_labels.append((j,target_label,t,component))
    scalar=[Fraction(0) for _ in sources]
    for k in range(3):
        for label,branch,count,_ in branches(k):
            if not count:continue
            path=BASE/f'theta10_leading_scalar_j0_adjoint_k{k}_{branch}.json'
            data=json.loads(path.read_text());paths.append(path)
            if data['copies']!=list(range(count)):raise AssertionError('scalar copy completeness')
            for copy,values in enumerate(data['scalar_coordinate_values_rational_pairs']):
                if len(values)!=1 or frac(values[0][1]):
                    raise AssertionError('scalar imaginary/nonunit target')
                scalar[index[(k,label,branch,copy)]]=frac(values[0][0])
    if len(sources)!=650 or len(rows)!=1320:
        raise AssertionError(('full source/target coverage',len(sources),len(rows)))
    pivots=echelon(rows)
    augmented=echelon(rows+[scalar])
    witness=scalar_normalized_kernel_witness(rows,scalar,pivots)
    report={'schema':'direct-splitting-fourform330-theta10-full-symbol-rank-v1',
            'passed':True,'source_columns':len(sources),'source_labels':sources,
            'target_real_rows':len(rows),'target_row_labels':row_labels,
            'selected_symbol_rank':len(pivots),'plus_scalar_rank':len(augmented),
            'scalar_normalized_kernel_witness':witness,
            'scalar_nonzero_columns':[(i,str(x)) for i,x in enumerate(scalar) if x],
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
            'boundary':'Complete j0..9 projected symbol target on all k0..10 invariant sources. '
                       'The sole tested scalar coordinate is radical-zero; other 16 scalar coordinates '
                       'and momentum lift remain open.'}
    out=BASE/'theta10_full_symbol_rank.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'source_columns':len(sources),'target_real_rows':len(rows),
                      'selected_symbol_rank':len(pivots),
                      'plus_scalar_rank':len(augmented)}))


if __name__=='__main__':main()
