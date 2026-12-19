#!/usr/bin/env python3
"""Read-only check of all 96 Weyl covector/kernel pairings."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_weyl32111_kernel_pairing import (
    A,DOC,P,Q,RAW101,KERNEL,HSHA,HISTORY,sha,WeylFrame,load_kernel,
)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args().receipt
    d=A.load(a)
    assert not d.get('blocker') and d['both_left_blocks_complete']
    assert d['retained_raw_101']==RAW101 and d['preserved_selected_crosses']==400
    k=DOC/'p05_full32_metric_d9_weyl32111_sparse_kernel-20261204.json'
    st=DOC/'p05_full32_metric_d9_genuine_final_constraint_family_static_H-20261204.json.gz'
    keys,K,cert=load_kernel(k,st,WeylFrame())
    assert d['kernel_audit']['kernel_file']==KERNEL and d['kernel_audit']['static_constraints']==HSHA
    assert all(d['kernel_audit'][key]==val for key,val in cert.items())
    h=DOC/'p05_full32_metric_d9_genuine_final_constraint_family-20261204.json'
    assert d['prior_attempt']==sha(h)==HISTORY
    prev=A.load(h)['selected']['left_results']
    vv=[]
    rows=[]
    expect=[(0,1),(0,2),(1,1),(1,2)]
    for i,band in enumerate(d['left_blocks']):
        assert band['left_copy']==i and band['signed_branch']['compared_nonzero']
        for j,x in enumerate(band['axes']):
            assert x['functional']==j+1 and x['transpose']==prev[i]['axes'][j]['right']
            assert x['charged_moves']==prev[i]['axes'][j]['physical_charge']
            z=np.zeros(len(keys),dtype=np.int64)
            for m,c in x['raw_covector']:
                assert 0<=m<len(keys) and 0<c<P and not z[m]
                z[m]=c
            assert int(np.count_nonzero(z))==900
            v=z@K%P
            assert v.tolist()==x['restriction']==[0]*24
            vv.append(v);rows.append(z)
    assert len(rows)==4
    M=np.asarray(vv).reshape(2,2,24).transpose(1,0,2).reshape(2,48)
    rk=Q.B.minor(M)['rank']
    ag=Q.B.minor(np.column_stack((M,d['target'])))['rank']
    assert (rk,ag)==(0,1)==(d['combined_quotient_rank'],d['combined_target_augmented_rank'])
    assert d['physical_charge']==6600724<=Q.CAP
    print(json.dumps(dict(schema='p05-direct-weyl-32111-paired-kernel-audit-v1',receipt=sha(a),prime=P,
                          source_keys_identical=True,verified_H_rows=cert['raw_constraints'][0],
                          kernel=KERNEL,checked_left_functional_pairs=expect,raw_covector_rank=Q.B.minor(np.array(rows))['rank'],
                          total_genuine_columns=48,kernel_pairings_verified=96,
                          paired_and_augmented_ranks=[rk,ag],combined_with_known_predecessor=[2,3],
                          modular_only=True,retained_raw_101=RAW101,selected_crosses_preserved=400),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
