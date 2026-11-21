#!/usr/bin/env python3
"""Certify that two theta-four coordinates detect the complete Spin9 scalar target."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as character
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta4_scalar_target_basis.json'
TARGETS=(417792,245760)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def lie_residual(source,h,i,j):
    spin=h[i]@h[j]/2
    action=[[(alpha,complex(spin[alpha,beta]))
             for alpha in range(32) if spin[alpha,beta]] for beta in range(32)]
    out=defaultdict(complex)
    for mask,value in source.items():
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            lower=-1 if (mask&(bit-1)).bit_count()&1 else 1
            old=mask^bit
            for alpha,coefficient in action[beta]:
                if old>>alpha&1:continue
                labels=[x for x in range(32) if old>>x&1]+[alpha]
                orientation=image.sign(labels)
                out[old|(1<<alpha)]+=value*coefficient*lower*orientation
    return sum(value!=0 for value in out.values())


def main():
    weights=character.character_weights()
    rho,weyl=character.weyl_signed_rho()
    scalar_dimension=character.multiplicity(weights[4],rho,weyl,(0,0,0,0))
    if scalar_dimension!=2:raise AssertionError('theta-four singlet count')
    columns=[]
    inputs=[]
    for index in (29,90):
        receipt=BASE/f'theta6_l_probe_column_{index}.json'
        payload=BASE/f'theta6_l_probe_column_{index}.sparse.json.gz'
        data=json.loads(receipt.read_text())
        if data['payload_sha256']!=sha(payload):raise AssertionError('probe payload hash')
        with gzip.open(payload,'rt') as handle:records=json.load(handle)['rows']
        column={mask:complex(re,im) for mask,re,im in records}
        if len(column)!=data['L330_theta4_support']:
            raise AssertionError('probe support')
        columns.append(column);inputs.extend((receipt,payload))
    h=scalar.frame()[2]
    checks={f'{i},{j}':[lie_residual(column,h,i,j) for column in columns]
            for i,j in itertools.combinations(range(9),2)}
    if any(any(pair) for pair in checks.values()):
        raise AssertionError('theta-four scalar Lie residual')
    matrix=[[image.gaussian(column.get(mask,0))[0] for column in columns]
            for mask in TARGETS]
    determinant=matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
    if determinant!=-17031168:raise AssertionError('coordinate determinant')
    coord_path=BASE/'theta6_l_two_coordinate.json'
    coord=json.loads(coord_path.read_text())
    for col,index in zip(columns,(29,90)):
        for j,mask in enumerate(TARGETS):
            expected=image.gaussian(col.get(mask,0))
            reading=coord['columns'][index][j]
            if reading!=[[expected[0],1],[expected[1],1]]:
                raise AssertionError('two-coordinate contract')
    mutated=dict(columns[0]);mutated[next(iter(mutated))]+=1
    mutation=lie_residual(mutated,h,0,8)
    if not mutation:raise AssertionError('mutation missed')
    report={'schema':'direct-splitting-fourform330-320-theta4-scalar-target-basis-v1',
            'passed':True,'theta4_scalar_target_dimension':scalar_dimension,
            'basis_source_columns':[29,90],
            'basis_supports':[len(column) for column in columns],
            'all36_lie_residuals':checks,
            'coordinate_masks':list(TARGETS),
            'coordinate_matrix':matrix,
            'coordinate_determinant':determinant,
            'mutation_H0_H8_residuals':mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (*inputs,coord_path)},
            'boundary':'The 2D Spin9-singlet theta-four scalar target is spanned by these two independent exact L330 images, so the two coordinate evaluations detect every invariant L330 output. This does not establish source P320 membership, generic-null lift, C_sigma or Fhat.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'dimension':scalar_dimension,'determinant':determinant,
                      'mutation_residuals':mutation}))


if __name__=='__main__':main()
