#!/usr/bin/env python3
"""Two-prime parity of exact compact k5 j4 columns with archived modular images."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import read_mod
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import read_compact

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_k5_compact_j4_mod_parity_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths=set();checks=[]
    for label,branch in BRANCHES:
        compact_path=BASE/f'theta12_source_highest_compact_k5_{label}_v1.bin'
        compact=read_compact(compact_path);paths.add(compact_path)
        exact=[]
        for target in ('16','128'):
            path=BASE/f'theta12_adjoint_k5_{branch}_j4_{target}_compact_v1.json'
            data=json.loads(path.read_text());paths.add(path)
            for i,values in enumerate(data['projected_d0_values_rational_pairs']):
                if target=='16':exact.append([])
                exact[i].extend(Fraction(*part) for pair in values for part in pair)
        assert len(exact)==compact['nullity'] and all(len(row)==356 for row in exact)
        for prime in (65519,65521):
            mod_path=BASE/f'theta12_sparse_kernel_k5_{label}_p{prime}.bin'
            mod=read_mod(mod_path);paths.add(mod_path)
            image_path=(BASE/f'theta12_k5_{branch}_mod_j4_image_v2.json' if prime==65521
                        else BASE/f'theta12_k5_{branch}_mod_j4_image_p{prime}_v1.json')
            image=json.loads(image_path.read_text())['image_columns_mod'];paths.add(image_path)
            assert len(image)==len(exact)==len(mod['free'])
            for i,(row,modrow,free) in enumerate(zip(exact,image,mod['free'])):
                scale=compact['vectors'][i][free]%prime
                assert scale
                assert all((value.numerator*pow(value.denominator,-1,prime)-
                            scale*old)%prime==0
                           for value,old in zip(row,modrow)),(branch,prime,i)
            checks.append({'branch':branch,'prime':prime,'copies':len(exact),
                           'real_rows_per_copy':356,'all_equal_up_to_free_coordinate_scale':True})
    assert sum(x['copies'] for x in checks)==366
    report={'schema':'direct-splitting-fourform330-theta12-k5-compact-j4-mod-parity-v1',
            'passed':True,'checks':checks,'exact_columns_per_prime':183,
            'real_rows_per_column':356,'two_prime_entrywise_parity':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Full entrywise modular parity of the exact compact k5 j4 symbol blocks. This controls basis normalization and projection ABI; exact first-lift membership is separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'checks':len(checks),'entries':183*356*2}))


if __name__=='__main__':main()
