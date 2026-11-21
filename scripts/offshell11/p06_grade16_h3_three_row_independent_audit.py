#!/usr/bin/env python3
"""Independent third-row replay and rank-three grade16 h3 necessary test."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as q_api
from p06_selector_exterior_block_rotor import transform
from p06_grade16_h3_hook_necessary_independent_audit import read_sparse

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=BASE/'actual-image-curvature-fourform-grade16-h3-complete-ambient-three-row-rank.json'
Q3=BASE/'actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json'
Q5=BASE/'actual-image-curvature-fourform-grade16-aux-hook-common-jets.json'
FULL=BASE/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
N2=BASE/'actual-image-curvature-fourform-grade16-h3-46241-n2-independent-audit.json'
OLD_INDEPENDENT=BASE/'actual-image-curvature-fourform-grade16-h3-hook-necessary-independent-audit.json'
OUT=BASE/'actual-image-curvature-fourform-grade16-h3-three-row-independent-audit.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    primary=json.loads(PRIMARY.read_text())
    q3=json.loads(Q3.read_text());q5=json.loads(Q5.read_text())
    full=json.loads(FULL.read_text());n2=json.loads(N2.read_text())
    old=json.loads(OLD_INDEPENDENT.read_text())
    assert all(x['passed'] for x in (primary,q3,q5,full,n2,old))
    assert len(n2['entries'])==4 and all(x['all_rows_zero'] for x in n2['entries'])
    blob=pbw_api.GAMMA.read_bytes();assert blob[:8]==b'SQPGATE1'
    gamma=np.frombuffer(blob,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=pbw_api.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    assert len(inverse)==65536
    raw=[];reports=[]
    for label,copy,data,factor in (('q3',1,q3,1),('q3',3,q3,1),('q5',1,q5,16)):
        if label=='q3':
            item=next(x for x in data['rows'] if x['label']==f'q3-20100-copy{copy}')
            block=next(x for x in item['blocks'] if x['height']==3)
            path=ROOT/block['payload'];expected=block['payload_sha256']
        else:
            item=next(x for x in data['entries'] if x['label']=='20100' and x['copy']==copy)
            block=next(x for x in item['blocks'] if x['height']==3)
            path=ROOT/block['split_payload'];expected=block['split_payload_sha256']
        assert sha(path)==expected
        unit=transform(read_sparse(path),forward)
        prepared=pbw_api.terms(sorted(unit.items()))
        after=defaultdict(int)
        for source_state,right_coefficient in q_api.right_charge_input(46241).items():
            for state,coefficient in pbw_api.source_action(source_state,prepared).items():
                after[state]+=right_coefficient*coefficient
        after={k:v for k,v in after.items() if v}
        image,_=q_api.left_f_after_t(after,pbw,inverse)
        value=factor*image.get(45673,0)
        raw.append(value)
        reports.append({'label':label,'copy':copy,'unit_terms':len(unit),
                        'after_T_support':len(after),'common_scale_target_row':value,
                        'full_Fhat_output':sorted(image.items())})
    assert raw==[1779148800,41604710400,65894400]
    branches={}
    for branch in ('plus','minus'):
        basis=full['branch_results'][branch]['integer_kernel_basis']
        third=[raw[0]*v[8]+raw[1]*v[9]+raw[2]*v[12] for v in basis]
        first_two=old['full10_kernel_rows_by_branch'][branch]
        assert third==primary['full10_kernel_rows_by_branch'][branch][2]
        matrix=[row[5:7]+[row[9]] for row in (*first_two,third)]
        a,b,c=matrix
        determinant=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
        assert determinant==-65901355687173466305331200000
        branches[branch]={'third_full_kernel_row':third,'minor_matrix':matrix,'determinant':determinant}
    receipt={'schema':'p06-grade16-h3-three-row-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),'third_target_source_reports':reports,
             'branches':branches,
             'N2_third_row_full_raw_weight_zero':True,
             'scope':'Separate exact h3 third-row rotor/right-Q→T→left-Fhat replay, plus exact determinant on the already independently audited first two rows. Complete ambient N2 third-row zero is bound to its separate independent receipt. This eliminates three hook kernel directions only as a necessary selector test; h5/h7 remain open.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Q3,Q5,FULL,N2,OLD_INDEPENDENT,pbw_api.PBW,pbw_api.GAMMA)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),branches['plus']['determinant'])


if __name__=='__main__':main()
