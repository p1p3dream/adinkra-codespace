#!/usr/bin/env python3
"""Turn lower minors into exact grade-13 ranks with the generic rank ceiling."""

import argparse
import json
from pathlib import Path

import numpy as np

from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_null_right_charge_bridges import rref
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def full_rank(dr,only_grade=None):
    f=dr/'receipt.json'; raw=dr/'blocks.npz'
    z=read(f)
    assert z['blocks_sha256']==sha(raw)
    grades=sorted(map(int,z['target_rows_by_grade']),reverse=True)
    if only_grade is not None:assert grades==[only_grade]
    A=np.load(raw)
    Z=np.block([[A[f'projected_{g}_{h}'] for h in grades] for g in grades])
    p=z['prime']
    cols=rref(Z,p)[1]
    rows=rref(Z[:,cols].T,p)[1]
    assert len(cols)==z['rank_lower_bounds_by_receiving_and_source_grade'][f'{min(grades)},{max(grades)}']
    assert not len(cols) or det_mod(Z[np.ix_(rows,cols)],p)
    return tuple(z['doubled_weight']),len(cols),min(grades)%4,sha(f),sha(raw)


def seal(generic,B,cutoff_inputs,below):
    J={tuple(x['doubled_highest_weight']):x for x in read(generic)['spin9_types']}
    b=read(B)
    T={tuple(x['doubled_highest_weight']):x for x in b['results']}
    inc={}
    if below:
        w,r,rem,a,f=full_rank(below,9)
        assert rem==13%4
        inc[w]=r,a,f
    ans=[]
    for dr in cutoff_inputs:
        w,opp,rem,receipt,raw=full_rank(dr)
        assert rem!=13%4
        t=T[w]
        z=t['rank_by_cutoff']
        gen=J[w]['generic_multiplicity']
        later=z['21']
        # Column grade nine has no component in receiving grades 13 and
        # above by weight regularity, so its lower minor adds independently
        # to the grade-13 prefix if supplied.
        extra,lower_receipt,lower_raw=inc.get(w,(0,None,None))
        U=min(gen-opp-extra-later['base_unit_rank'],later['positive_rank_interval'][1])
        L=later['positive_rank_interval'][0]
        assert L<=U
        assert z['17']['positive_rank_interval'][0]==L
        exact=U==L
        ans.append(dict(doubled_highest_weight=w,generic_multiplicity=gen,
            opposite_residue_rank_lower_bound=opp,opposite_receipt_sha256=receipt,opposite_blocks_sha256=raw,
            independent_grade9_unit_rank_lower_bound=extra,grade9_receipt_sha256=lower_receipt,grade9_blocks_sha256=lower_raw,
            grade13_by_cutoff_21_positive_rank_interval=[L,U],
            exact_first_order_multiplicity=L if exact else None,
            higher_pivots_into_grade13_zero=exact,
            resolved_full_grade13_row_for_type=exact,
            regular_PBW_first_order_rank=L*J[w]['irrep_dimension']*256 if exact else None))
    assert len(ans)==3
    return dict(schema='11d-grade13-opposite-residue-exact-rank-v1',
                input_sha256={'generic':sha(generic),'previous_prefixes':sha(B)},
                rows=ans,exact_types=sum(x['resolved_full_grade13_row_for_type'] for x in ans),
                no_exact_zero_from_deficient_modular_rank=True)


if __name__=='__main__':
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('generic',type=Path)
    t.add_argument('B',type=Path)
    t.add_argument('cutoff_inputs',nargs='+',type=Path)
    t.add_argument('--below',type=Path)
    print(json.dumps(seal(**vars(t.parse_args())),indent=2,sort_keys=True))
