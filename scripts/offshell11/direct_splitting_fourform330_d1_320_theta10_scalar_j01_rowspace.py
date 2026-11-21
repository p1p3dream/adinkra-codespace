#!/usr/bin/env python3
"""Whole degree-ten p0 and lift rowspace versus scalar target grades zero and one."""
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
    cokernel_path=BASE/'theta12_necessary_j012_cokernel.json'
    cokernel=json.loads(cokernel_path.read_text())
    assert cokernel['passed'] and cokernel['cokernel_dimension']==3
    paths.append(cokernel_path)
    momentum={}
    for j in range(3):
        for target_label in ('16','128'):
            pair_path=BASE/f'theta11_pair_j{j}_{target_label}.json'
            if not pair_path.exists():continue
            dim=json.loads(pair_path.read_text())['paired_invariant_target_dimension']
            paths.append(pair_path)
            for t in range(dim):momentum[(j,target_label,t)]=[Fraction(0) for _ in sources]
            for label,branch,count,_ in branches(j):
                if not count:continue
                path=BASE/f'theta10_momentum_pullback_k{j}_{branch}_j{j}_{target_label}.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['copies']==list(range(count))
                for copy,values in enumerate(data['projected_momentum_values_rational_pairs']):
                    assert len(values)==dim
                    source=index[(j,label,branch,copy)]
                    for t,(re,im) in enumerate(values):
                        assert not frac(im)
                        momentum[(j,target_label,t)][source]=frac(re)
    obstruction=[]
    for item in cokernel['basis']:
        row=[Fraction(0) for _ in sources]
        for (j,label,t,component),(num,den) in item['support']:
            assert component=='re'
            vector=momentum[(j,label,t)]
            q=Fraction(num,den)
            for i,value in enumerate(vector):row[i]+=q*value
        obstruction.append(row)
    assert len(obstruction)==3
    prior=BASE/'theta10_full_symbol_rank.json'
    prior_data=json.loads(prior.read_text());paths.append(prior)
    fixed=prior_data['scalar_normalized_kernel_witness']['support']
    for row,item in zip(obstruction,cokernel['basis']):
        value=sum(row[i]*Fraction(num,den) for i,num,den in fixed)
        assert value*4*23950080==frac(item['defect_response'])
    scalar1=[Fraction(0) for _ in sources]
    for k in (1,2,3):
        for label,branch,count,_ in branches(k):
            if not count:continue
            path=BASE/f'theta10_scalar_all_j1_k{k}_{branch}.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['copies']==list(range(count))
            for copy,values in enumerate(data['scalar_coordinate_values_rational_pairs']):
                assert len(values)==1 and not frac(values[0][1])
                scalar1[index[(k,label,branch,copy)]]=frac(values[0][0])
    pivots=echelon(rows)
    with_obstruction=echelon(rows+obstruction)
    with_scalar=echelon(rows+obstruction+[scalar])
    witness=scalar_normalized_kernel_witness(rows+obstruction,scalar,with_obstruction)
    with_scalar1=echelon(rows+obstruction+[scalar1])
    witness1=scalar_normalized_kernel_witness(rows+obstruction,scalar1,with_obstruction)
    report={'schema':'direct-splitting-fourform330-theta10-scalar-j01-rowspace-v1',
            'passed':True,'source_columns':len(sources),'source_labels':sources,
            'target_real_rows':len(rows),'target_row_labels':row_labels,
            'p0_symbol_rank':len(pivots),
            'plus_three_obstruction_rank':len(with_obstruction),
            'plus_scalar_j0_rank':len(with_scalar),
            'plus_scalar_j1_rank':len(with_scalar1),
            'obstruction_rows':[[[v.numerator,v.denominator] for v in row] for row in obstruction],
            'scalar_normalized_kernel_witness':witness,
            'scalar_j1_normalized_kernel_witness':witness1,
            'scalar_j1_nonzero_columns':[(i,str(x)) for i,x in enumerate(scalar1) if x],
            'scalar_nonzero_columns':[(i,str(x)) for i,x in enumerate(scalar) if x],
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
            'boundary':'Complete p0 invariant symbol rows and three necessary theta12 j0..2 lift obstruction pullbacks on all650 invariant source channels. Tests scalar target j0 and j1 coordinates only. A surviving rowspace witness would be necessary, not sufficient, because off-support momentum lift remains open.'}
    out=BASE/'theta10_scalar_j01_rowspace.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'source_columns':len(sources),'p0_rank':len(pivots),
                      'plus_obstruction_rank':len(with_obstruction),
                      'plus_scalar_j0_rank':len(with_scalar),
                      'plus_scalar_j1_rank':len(with_scalar1),
                      'j1_witness_support':len(witness1['support']) if witness1 else 0}))


if __name__=='__main__':main()
