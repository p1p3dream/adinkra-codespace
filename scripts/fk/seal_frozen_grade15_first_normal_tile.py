#!/usr/bin/env python3
"""Verify the projected first-normal blocks and seal a nonvanishing minor if found."""

import argparse
import json
from pathlib import Path

import numpy as np

from frozen_spin9_extremal import POS, SIM
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_literal_highest import LiteralPackets
from verify_descendant_prolongation_certificate import sha


def det_mod(matrix,p):
    a=matrix.copy()%p
    d=1
    for j in range(len(a)):
        z=np.flatnonzero(a[j:,j])
        if not len(z):return 0
        k=j+int(z[0])
        if j!=k:
            a[[j,k]]=a[[k,j]]
            d=-d
        u=int(a[j,j])
        d=d*u%p
        a[j+1:]=(a[j+1:]-(a[j+1:,j]*pow(u,-1,p)%p)[:,None]*a[j])%p
    return d


def verify(root,cap,runs,archived_null=None):
    cap_info=json.loads(cap.read_text())
    assert cap_info['only_possible_positive_tile_after_unit_closure']['source_grade']==19
    assert cap_info['only_possible_positive_tile_after_unit_closure']['rank_interval_regular_PBW']==[0,642048]
    cl=root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json'
    dig=sha(cl)
    D=json.loads(cl.read_text())
    reports=[]
    for dr in runs:
        receipt=dr/'receipt.json'; fn=dr/'blocks.npz'
        j=json.loads(receipt.read_text())
        p,I=j['prime'],j['imaginary_unit']
        w=tuple(j['doubled_highest_weight'])
        assert w==(12,0,0,0) and I*I%p==p-1 and j['independent_raw_null_checks']>=3
        assert j['input_sha256']['clifford']==dig and j['blocks_sha256']==sha(fn)
        data=np.load(fn)
        if j.get('archived_null_block_reused'):
            assert archived_null and sha(archived_null)==j['archived_null_matrix_sha256']
            actual=np.fromfile(archived_null,dtype='<u2').reshape(data['raw15'].shape)
            assert np.array_equal(actual,data['raw15'])
        for g,raw,proj in ((15,'raw15','p15'),(19,'raw19','p19'),(15,'normal19to15','pnormal')):
            Q=LiteralPackets(D,p,I,(25-g)//2)
            U=data[proj]
            assert np.array_equal(Q.project(w,data[raw]),U)
            for a in SIM:
                _,z=Q.take_step(w,U,POS.index(a),0)
                assert not z.any()
        A,B,V=(data[k] for k in ('p19','p15','pnormal'))
        assert [len(rref(M,p)[1]) for M in (A,B)]==[4,11]
        assert V.shape==(B.shape[0],A.shape[1])
        Z=np.block([[A,np.zeros((A.shape[0],B.shape[1]),dtype=np.int64)],[V,B]])
        cols=rref(Z,p)[1]
        rows=rref(Z[:,cols].T,p)[1]
        assert len(rows)==len(cols)==j['joint_rank'] and len(cols) in (15,16)
        minor=Z[np.ix_(rows,cols)]
        det=det_mod(minor,p)
        assert det
        reports.append(dict(prime=p,rank=len(cols),source_receipt_sha256=sha(receipt),
                            blocks_sha256=sha(fn),minor_rows=rows,minor_columns=cols,
                            minor_determinant=det,minor_entries=minor.tolist()))
    positive=any(x['rank']==16 for x in reports)
    return dict(schema='11d-frozen-grade15-first-normal-tile-minor-v1',
                weight=[12,0,0,0],source_grade=19,target_grade=15,
                structural_bound_sha256=sha(cap),clifford_fixture_sha256=dig,
                independent_minor_replays=reports,
                exact_tile_rank_multiplicity=1 if positive else None,
                exact_tile_rank_regular_PBW=642048 if positive else None,
                no_exact_zero_claim_if_all_finite_field_ranks_are_15=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('cap',type=Path)
    p.add_argument('runs',type=Path,nargs='+')
    p.add_argument('--archived-null',type=Path)
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
