#!/usr/bin/env python3
"""All-generator Spin9 source covariance of the sextic scalar-positive witness."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_full_witness as witness
import direct_splitting_fourform330_d1_320_primal_variance_canary as lie
import direct_splitting_fourform330_scalar_gate as scalar

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta6_full_lie.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    with gzip.open(witness.SOURCE_PAYLOAD,'rt') as handle:
        rows=json.load(handle)['rows']
    source={(tuple(form),mask):complex(re,im)
            for form,mask,re,im in rows}
    if len(source)!=471520:raise AssertionError('source support')
    h=scalar.frame()[2]
    checks={f'{i},{j}':lie.lie_residual(source,h,i,j)
            for i,j in itertools.combinations(range(9),2)}
    if any(checks.values()):raise AssertionError('full sextic source Lie residual')
    key=next(iter(source))
    source[key]+=1
    mutation=lie.lie_residual(source,h,0,8)
    if not mutation:raise AssertionError('source mutation undetected')
    report={'schema':'direct-splitting-fourform330-320-theta6-full-lie-v1',
            'passed':True,'source_support':len(source),
            'generators_checked':len(checks),
            'nonzero_residuals':sum(checks.values()),
            'one_coefficient_mutation_H0_H8_residuals':mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (witness.OUT,witness.SOURCE_PAYLOAD)},
            'boundary':'All36 Cartesian Spin9 Lie checks on the complete 471520-term source. The projected P320 symbol is separately zero on all full rows; generic-null momentum lift remains open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'generators':len(checks),'mutation_residuals':mutation}))


if __name__=='__main__':main()
