#!/usr/bin/env python3
"""Verify exact nonzero grade-13 first-normal minors against character caps."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_cartan_rank_dimensions import actual_fock
from frozen_spin9_extremal import hw_mults
from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_literal_highest import target_chars
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def verify(root,caps,calc):
    c=root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json'
    a=root/'physical-dual-typed-first-local-gauge-20261119'/'frozen-null-flat-source-all-grades-20261119'
    previous=a/'precursor-quadratic-channels'/'final'/'sealed.json'
    R=calc/'receipt.json'
    x=read(R)
    assert x['input_sha256']['clifford']==sha(c) and x['input_sha256']['caps']==sha(caps)
    p=x['prime']
    assert x['imaginary_unit']**2%p==p-1
    F=Counter(actual_fock(read(c)).values())
    targets={g:hw_mults(target_chars((g+1)//2,F)[0]) for g in (13,17)}
    assert all(targets.values())
    tab={tuple(z['doubled_highest_weight']):z for z in read(caps)['tested_types']}
    prior={tuple(z['doubled_highest_weight']):z for z in read(previous)['types']}
    proof=[]
    for z in x['results']:
        w=tuple(z['doubled_highest_weight'])
        b=tab[w]
        assert b['unit_rank_exact'] and b['positive_tile_rank_upper_bound']==1
        assert [(y['source_grade'],y['order']) for y in b['higher_source_options']]==[(17,1)]
        assert z['rank17']==targets[17].get(w,0)
        assert targets[13][w]==b['raw_target_multiplicity']==b['unit_rank_ceiling']+1
        assert z['rank13']==b['unit_rank_ceiling']
        f=calc/('w-'+'_'.join(map(str,w)))/'blocks.npz'
        assert sha(f)==z['blocks_sha256']
        v=np.load(f)
        A,B,N=v['P17'],v['P13'],v['PN']
        Z=np.block([[A,np.zeros((A.shape[0],B.shape[1]),dtype=np.int64)],[N,B]])
        ids=z['minor_rows'],z['minor_columns']
        m=Z[np.ix_(*ids)]
        assert m.tolist()==z['minor_entries'] and det_mod(m,p)==z['minor_determinant']!=0
        assert len(ids[0])==len(ids[1])==z['joint_rank']
        n=z['joint_rank']-z['rank17']-z['rank13']
        assert n==z['finite_field_increment'] and n in (0,1)
        exact=None
        if n and w in prior:
            q=prior[w]
            lists=[k for k in q['multiplicities_exponents_0_1_2_allowed'] if k[1]>0]
            if len(lists)==1:exact=lists[0]
        proof.append(dict(doubled_highest_weight=w,prime=p,minor_determinant=z['minor_determinant'],
                          exact_tile_rank_multiplicity=1 if n else None,
                          exact_tile_rank_regular_PBW=256*b['irrep_dimension'] if n else None,
                          exact_full_type_smith_counts_exponents_0_1_2=exact,
                          matrix_hash=z['blocks_sha256']))
    assert len(proof)==3
    return dict(schema='11d-frozen-grade13-isolated-normal-tiles-seal-v1',
                input_sha256=dict(caps=sha(caps),receipt=sha(R),clifford=sha(c),previous_types=sha(previous)),
                source_grade=17,receiving_grade=13,
                types=proof,
                exact_positive_tile_rank_lower_bound_regular_PBW=sum(x['exact_tile_rank_regular_PBW'] or 0 for x in proof),
                zero_residue_is_not_exact_zero=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','caps','calc'):p.add_argument(k,type=Path)
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
