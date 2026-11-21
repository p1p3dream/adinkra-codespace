#!/usr/bin/env python3
"""Pull complete theta10 cokernel to all scalar-capable theta8 source channels."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
LEFT=BASE/'theta10_coupled_left_nullspace.json'
WITNESS=BASE/'theta8_leading_28term_selected_difference.json'
SECTORS=((3,'128'),(3,'16'),(4,'128'),(4,'16'),(5,'128'),(5,'16'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def target_path(j,label):
    return (BASE/'theta9_pair_j3_128.json' if (j,label)==(3,'128')
            else BASE/f'theta9_pair_j{j}_{label}_sector_v2.json')


def rank(rows):
    pivots={}
    for old_row in rows:
        row={i:value for i,value in enumerate(old_row) if value}
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                scale=row[lead]
                pivots[lead]={i:value/scale for i,value in row.items()}
                break
            scale=row[lead]
            for i,value in old.items():
                next_value=row.get(i,0)-scale*value
                if next_value:row[i]=next_value
                else:row.pop(i,None)
    return len(pivots)


def main():
    left=json.loads(LEFT.read_text())
    witness=json.loads(WITNESS.read_text())
    if left['left_nullity']!=12 or not witness['passed']:
        raise AssertionError('left/witness provenance')
    target={sector:json.loads(target_path(*sector).read_text()) for sector in SECTORS}
    starts={};offset=0
    for sector in SECTORS:
        starts[sector]=offset
        offset+=target[sector]['paired_invariant_target_dimension']
    if offset!=372:raise AssertionError('target complex rows')
    functionals=[{i:Fraction(n,d) for i,n,d in separator['weights']}
                 for separator in left['separators']]
    labels=[];obstruction=[];scalar=[];momenta=[];bindings={}
    for path in (LEFT,WITNESS,*[target_path(*sector) for sector in SECTORS]):
        bindings[str(path.relative_to(ROOT))]=sha(path)
    for k in (3,4,5):
        for branch in ('126','84p','84n','36'):
            external='84' if branch.startswith('84') else branch
            highest=BASE/f'theta8_highest_k{k}_{external}.json'
            source=json.loads(highest.read_text())
            expected=source['multiplicity']
            lpath=BASE/f'theta8_scalar_adjoint_k{k}_{branch}.json'
            ldata=json.loads(lpath.read_text())
            if ldata['copies']!=list(range(expected)):
                raise AssertionError('scalar copy completeness')
            sector_data={}
            for t in ('128','16'):
                path=BASE/f'theta8_momentum_adjoint_k{k}_{branch}_j{k}_{t}.json'
                data=json.loads(path.read_text())
                if data['copies']!=list(range(expected)):
                    raise AssertionError('momentum copy completeness')
                sector_data[t]=data
                bindings[str(path.relative_to(ROOT))]=sha(path)
            bindings[str(lpath.relative_to(ROOT))]=sha(lpath)
            bindings[str(highest.relative_to(ROOT))]=sha(highest)
            for copy in range(expected):
                vector=[Fraction(0) for _ in range(372)]
                for t in ('128','16'):
                    data=sector_data[t]
                    for i,(real,imag) in enumerate(
                            data['projected_momentum_values_rational_pairs'][copy]):
                        if imag!=[0,1]:raise AssertionError('momentum real-form ABI')
                        vector[starts[k,t]+i]=Fraction(*real)
                scalars=[]
                for real,imag in ldata['scalar_coordinate_values_rational_pairs'][copy]:
                    if imag!=[0,1]:raise AssertionError('scalar real-form ABI')
                    scalars.append(Fraction(*real))
                labels.append([k,branch,copy]);momenta.append(vector);scalar.append(scalars)
                obstruction.append([sum(weight*vector[i] for i,weight in functional.items())
                                    for functional in functionals])
    if len(labels)!=180 or len(set(map(tuple,labels)))!=180:
        raise AssertionError('scalar-capable source completeness')
    by_label={tuple(label):i for i,label in enumerate(labels)}
    combined=[Fraction(0) for _ in range(372)]
    combined_scalar=[Fraction(0),Fraction(0)]
    for k,branch,copy,coefficient in witness['coefficients']:
        index=by_label[k,branch,copy]
        for i,value in enumerate(momenta[index]):combined[i]+=coefficient*value
        for i,value in enumerate(scalar[index]):combined_scalar[i]+=coefficient*value
    defect=[Fraction(value) for sector in SECTORS
            for pair in target[sector]['projected_momentum_values'] for value in pair[:1]]
    if combined!=defect:
        first=next(i for i,(a,b) in enumerate(zip(combined,defect)) if a!=b)
        raise AssertionError(('fixed witness momentum direct replay',first,
                              combined[first],defect[first]))
    if combined_scalar!=[Fraction(3717120),Fraction(-50181120)]:
        raise AssertionError(('fixed witness scalar replay',combined_scalar))
    obsrows=[[column[i] for column in obstruction] for i in range(12)]
    lrows=[[column[i] for column in scalar] for i in range(2)]
    obsrank=rank(obsrows)
    lrank=rank(lrows)
    augrank=rank(obsrows+lrows)
    out=BASE/'theta8_allsource_theta10_obstruction_pullback.json'
    report={'schema':'direct-splitting-fourform330-theta8-allsource-obstruction-pullback-v1',
            'passed':True,'source_channels':180,'outer_source_channels_structurally_zero':100,
            'theta10_cokernel_dimension':12,'obstruction_pullback_rank':obsrank,
            'scalar_row_rank':lrank,'obstruction_plus_scalar_rank':augrank,
            'scalar_contained_in_obstruction_rowspace':augrank==obsrank,
            'source_labels':labels,
            'obstruction_columns':[[[x.numerator,x.denominator] for x in column]
                                   for column in obstruction],
            'scalar_columns':[[[x.numerator,x.denominator] for x in column]
                              for column in scalar],
            'fixed_witness_momentum_replay_all_372':True,
            'fixed_witness_scalar_replay':[int(x) for x in combined_scalar],
            'bindings':bindings,
            'boundary':'This tests whether the complete 12D theta10 necessary cokernel '
                       'alone detects both L330 scalar coordinates on all 280 theta8 '
                       'invariant source channels. If not, the p0 P320 symbol kernel '
                       'must be imposed before any all-scalar first-lift conclusion.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'obstruction_rank':obsrank,'scalar_rank':lrank,
                      'augmented_rank':augrank}),flush=True)


if __name__=='__main__':main()
