#!/usr/bin/env python3
"""Certify the complete simple-factor profile in frozen type (8,8,6,2)."""

import argparse
import json
from pathlib import Path

import numpy as np

from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_null_right_charge_bridges import rref
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def verify(quadratic,first_normal,reference):
    w=(8,8,6,2)
    root=reference/'receipt.json'
    f=reference/'blocks.npz'
    data=read(root)
    assert data['blocks_sha256']==sha(f) and tuple(data['doubled_weight'])==w
    p=data['prime']
    assert p==257
    prior,=[x for x in read(quadratic)['types'] if tuple(x['doubled_highest_weight'])==w]
    assert prior['generic_multiplicity']==5
    assert prior['strict_projection_simple_factors']==0
    assert [(x['grade'],x['verified_unit_lower_bound'],x['unit_upper_bound']) for x in prior['units']]==[
        (13,1,1),(15,1,1),(17,1,1)]
    source={int(k):v for k,v in prior['quotient_source_by_grade'].items()}
    target={int(k):v for k,v in prior['target_by_grade'].items()}
    assert source=={13:1,15:2,17:2,19:1}
    assert target=={9:1,11:1,13:2,15:1,17:1}
    tile,=[x for x in read(first_normal)['types'] if tuple(x['doubled_highest_weight'])==w]
    assert tile['exact_tile_rank_multiplicity']==1
    assert read(first_normal)['source_grade']==17 and read(first_normal)['receiving_grade']==13
    M=np.load(f)
    A,B,C=(M[x] for x in ('projected_15_15','projected_11_15','projected_11_11'))
    assert A.shape[1]==B.shape[1] and C.shape[0]==B.shape[0]
    assert not C.any()
    Z=np.vstack([A,B])
    cols=rref(Z,p)[1]
    rows=rref(Z[:,cols].T,p)[1]
    assert len(rows)==len(cols)==data['rank_lower_bounds_by_receiving_and_source_grade']['11,15']==2
    minor=Z[np.ix_(rows,cols)]
    det=det_mod(minor,p)
    assert det
    # Two target multiplicities and one already occupied local unit.
    assert target[11]+target[15]==2 and data['rank_lower_bounds_by_receiving_and_source_grade']['15,15']==1
    assert data['rank_lower_bounds_by_receiving_and_source_grade']['11,11']==0
    # The new pivot differs by one normal power. The first independently
    # verified pivot is in the other residue class, so neither can
    # account for the other.
    n=prior['irrep_dimension']*256
    return dict(schema='11d-frozen-8862-complete-normal-profile-v1',
                input_sha256={'quadratic_types':sha(quadratic),'grade13_first_normal':sha(first_normal),
                              'reference':sha(root),'blocks':sha(f)},
                doubled_highest_weight=w,
                simple_tiles={'17_to_13':n,'15_to_11':n},
                second_tile_modular_minor={'prime':p,'rows':rows,'columns':cols,
                                          'entries':minor.tolist(),'determinant':det},
                exact_smith_counts_exponents_0_1_2=[3,2,0],
                regular_PBW_counts_exponents_0_1_2=[3*n,2*n,0])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('quadratic','first_normal','reference'):
        p.add_argument(k,type=Path)
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
