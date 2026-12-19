#!/usr/bin/env python3
"""Independent third-prime check of the exact theta13 j7 type16 compact basis."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import read_mod
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import read_compact

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
REPORT=BASE/'theta13_first_lift_highest_compact_k7_16_v1.json'
BINARY=BASE/'theta13_first_lift_highest_compact_k7_16_v1.bin'
MOD=BASE/'theta13_first_lift_sparse_k7_16_v1_sorted_fast2_p65521.bin'
OUT=BASE/'theta13_first_lift_k7_16_third_prime_audit_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    report=json.loads(REPORT.read_text())
    assert report['passed'] and report['basis_binary_sha256']==sha(BINARY)
    assert report['primes']==[65519,65497]
    basis=read_compact(BINARY);mod=read_mod(MOD)
    assert (basis['degree'],basis['k'],basis['width'],basis['nullity'])==(
        13,7,mod['width'],mod['nullity'])
    assert (mod['prime'],mod['rank'],mod['nullity'])==(65521,388686,34)
    checked=0
    for vector,mod_vector,free in zip(basis['vectors'],mod['vectors'],mod['free']):
        factor=pow(vector[free]%mod['prime'],-1,mod['prime'])
        for exact,observed in zip(vector,mod_vector):
            assert exact*factor%mod['prime']==observed
            checked+=1
    out={'schema':'direct-splitting-fourform330-theta13-j7-16-third-prime-audit-v1',
         'passed':True,'third_prime':65521,'basis_vectors':34,
         'coefficients_compared':checked,'all_coefficients_equal':True,
         'bindings':{str(p.relative_to(ROOT)):sha(p)
                     for p in (REPORT,BINARY,MOD,Path(__file__))},
         'boundary':'Third-prime audit of an already exact raising-kernel basis; target pairing and first-lift images are separate.'}
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'coefficients':checked}))


if __name__=='__main__':main()
