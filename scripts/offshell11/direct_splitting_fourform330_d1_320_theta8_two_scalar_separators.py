#!/usr/bin/env python3
"""Two exact theta-eight row separators and their theta-six scalar pullbacks."""
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_exact_separator as first

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_two_scalar_separators.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def residue(columns,vector):
    out={}
    for coefficient,col in zip(vector,columns):
        if coefficient:
            for key,value in col.items():out[key]=out.get(key,0)+coefficient*value
    return {key:value for key,value in out.items() if value}


def evaluate(separator,column):
    return sum(value*column.get(tuple(row),0)
               for row,value in zip(separator['rows'],separator['integer_functional']))


def coordinate_relation(values,coordinates):
    for i in range(len(values)):
        a,b=coordinates[i]
        for j in range(i+1,len(values)):
            c,d=coordinates[j];det=a*d-b*c
            if det:
                x=Fraction(values[i]*d-values[j]*b,det)
                y=Fraction(a*values[j]-c*values[i],det)
                agrees=all(x*u+y*v==w for (u,v),w in zip(coordinates,values))
                return {'pivot_indices':[i,j],
                        'coefficients':[[x.numerator,x.denominator],
                                        [y.numerator,y.denominator]],
                        'agrees_on_all_23':agrees}
    raise AssertionError('scalar coordinate rank below two')


def main():
    sources,labels,source_bindings=first.load()
    residual_path=BASE/'theta6_all_kernel_residuals.json'
    report=json.loads(residual_path.read_text())
    payload=ROOT/report['payload']
    if sha(payload)!=report['payload_sha256']:raise AssertionError('residual hash')
    with gzip.open(payload,'rt') as handle:
        raw=json.load(handle)['columns']
    columns=[{(a,alpha,mask,z):value for a,alpha,mask,re,im in col
              for z,value in enumerate((re,im)) if value} for col in raw]
    if len(columns)!=105:raise AssertionError('source count')
    kernel_path=BASE/'theta6_selected_kernel.json'
    kernel=json.loads(kernel_path.read_text())
    residuals=[residue(columns,vector) for vector in kernel['basis']]
    if len(residuals)!=23:raise AssertionError('kernel dimension')
    prior_path=BASE/'theta8_exact_separator.json'
    prior=json.loads(prior_path.read_text())
    if evaluate(prior,residuals[13])!=prior['residual_response']:
        raise AssertionError('first separator response')
    augmented=sources+[residuals[13]]
    pivots,chosen,extra=first.modular_basis(augmented,residuals[14])
    if len(chosen)!=62 or extra is None:
        raise AssertionError(('second modular quotient',len(chosen),extra))
    support=pivots+[extra]
    weights=first.solve(pivots,chosen,extra,augmented)
    second={'rows':[list(key) for key in support],
            'integer_functional':weights}
    violations=[labels[j] for j,col in enumerate(sources)
                if evaluate(second,col)]
    if violations:raise AssertionError(('second source annihilation',violations[:5]))
    if evaluate(second,residuals[13]):
        raise AssertionError('second failed to annihilate first residual')
    response14=evaluate(second,residuals[14])
    if not response14:raise AssertionError('second residual not detected')
    response1=[evaluate(prior,col) for col in residuals]
    response2=[evaluate(second,col) for col in residuals]
    scalar_path=BASE/'theta6_l_two_coordinate.json'
    scalar=json.loads(scalar_path.read_text())
    coordinates=[]
    for entry in scalar['selected_kernel_L_residuals']:
        if entry[0][1]!=[0,1] or entry[1][1]!=[0,1]:
            raise AssertionError('imaginary scalar')
        coordinates.append((Fraction(*entry[0][0]),Fraction(*entry[1][0])))
    relation1=coordinate_relation(response1,coordinates)
    relation2=coordinate_relation(response2,coordinates)
    if not relation1['agrees_on_all_23']:
        raise AssertionError('first scalar relation')
    if relation2['agrees_on_all_23']:
        a,b=(Fraction(*x) for x in relation1['coefficients'])
        c,d=(Fraction(*x) for x in relation2['coefficients'])
        determinant=a*d-b*c
    else:determinant=None
    mutation_row=next(row for row,value in zip(support,weights) if value
                      and any(col.get(row,0) for col in sources))
    mutated_source=next(j for j,col in enumerate(sources)
                        if col.get(mutation_row,0))
    mutation_response=weights[support.index(mutation_row)]
    if not mutation_response:raise AssertionError('mutation undetected')
    output={'schema':'direct-splitting-fourform330-320-theta8-two-scalar-separators-v1',
            'passed':True,'source_columns':len(sources),
            'selected_symbol_kernel_dimension':len(residuals),
            'source_modular_rank':61,
            'source_plus_first_modular_rank':62,
            'source_plus_two_modular_rank':63,
            'first_separator_sha256':sha(prior_path),
            'second_separator':second,
            'second_source_violation_count':len(violations),
            'second_first_residual_response':evaluate(second,residuals[13]),
            'second_residual14_response':response14,
            'first_kernel_responses':response1,
            'second_kernel_responses':response2,
            'first_scalar_relation':relation1,
            'second_scalar_relation':relation2,
            'scalar_relation_determinant':(
                [determinant.numerator,determinant.denominator]
                if determinant is not None else None),
            'two_scalar_rows_obstructed_on_selected_kernel':(
                relation2['agrees_on_all_23'] and determinant!=0),
            'one_entry_mutation':{'source_index':mutated_source,
                                  'row':list(mutation_row),
                                  'response_change':mutation_response},
            'bindings':{**source_bindings,
                        **{str(path.relative_to(ROOT)):sha(path)
                           for path in (residual_path,payload,kernel_path,
                                        prior_path,scalar_path)}},
            'boundary':'If two scalar relations are independent, every theta-six source in the full p=0 P320 symbol kernel, which is contained in the selected 23D kernel, with nonzero L330 scalar coordinates fails the theta-seven equation modulo theta-eight correction on this selected target row set. This is a scoped first-lift exclusion only. Independent original-coefficient replay and C_sigma/Fhat remain separate.'}
    OUT.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'second_response':response14,
                      'second_scalar_relation':relation2,
                      'determinant':output['scalar_relation_determinant'],
                      'all_scalar_obstructed':output['two_scalar_rows_obstructed_on_selected_kernel']}),flush=True)


if __name__=='__main__':main()
