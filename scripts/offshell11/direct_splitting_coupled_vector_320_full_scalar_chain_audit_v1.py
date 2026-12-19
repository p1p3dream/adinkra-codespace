#!/usr/bin/env python3
"""Verify every input hash in the complete scalar constraint certificate chain."""

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'coupled_vector_320_full_scalar_chain_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    names=[
        'coupled_vector_320_radical_module_k5_v1.json',
        'coupled_vector_320_factorized_radical_k5_bands_v1.json',
        'coupled_vector_320_factorized_scalar_k5_bands_v1.json',
        *(f'coupled_vector_320_normalized_scalar_first{n}_v1.json'
          for n in (64,95,132,173,220)),
        'coupled_vector_320_normalized_scalar_full_v1.json',
        'coupled_vector_320_full_scalar_hodge_upper_audit_v1.json',
        'coupled_vector_320_full_scalar_hodge_all_bands_audit_v1.json',
        'coupled_vector_320_full_scalar_independent_modular_audit_v1.json',
        'coupled_vector_320_scalar_s0_exact_kernel_v1.json',
        'coupled_vector_320_scalar_dvr_valuation_v1.json',
    ]
    for k in range(6,17):
        names.extend((f'coupled_vector_320_radical_module_k{k}_v1.json',
                      f'coupled_vector_320_factorized_radical_k{k}_bands_v1.json',
                      f'coupled_vector_320_factorized_scalar_k{k}_bands_v1.json'))
    assert len(names)==47
    checks=0
    receipts=[]
    for name in names:
        path=BASE/name
        data=json.loads(path.read_text())
        assert data['passed']
        for relative,expected in data['input_sha256'].items():
            source=ROOT/relative
            assert source.exists(),(name,relative)
            assert sha(source)==expected,(name,relative)
            checks+=1
        receipts.append({'path':str(path.relative_to(ROOT)),
                         'sha256':sha(path),
                         'input_hashes_checked':len(data['input_sha256'])})
    assert checks==644
    report={
        'schema':'coupled-vector-320-full-scalar-chain-audit-v1',
        'passed':True,
        'receipts_checked':len(receipts),
        'input_hashes_checked':checks,
        'all_inputs_present_and_hash_equal':True,
        'receipts':receipts,
        'auditor_sha256':sha(Path(__file__)),
        'boundary':'File-integrity audit of the complete scalar certificate chain. It does not independently validate mathematical code or expand the theorem scope.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'receipts':len(receipts),
                      'input_hashes':checks}))


if __name__=='__main__':
    main()
