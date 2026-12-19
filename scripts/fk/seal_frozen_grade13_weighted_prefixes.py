#!/usr/bin/env python3
"""Certify weighted grade-13 prefixes when their actual minors reach the caps."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_cartan_rank_dimensions import actual_fock
from frozen_spin9_extremal import hw_mults
from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_literal_highest import target_chars
from seal_frozen_null_right_charge_bridges import rref
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def verify(root,structure,runs):
    snap=read(structure)
    fixture=root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json'
    assert sha(fixture)==snap['input_sha256']['clifford']
    F=Counter(actual_fock(read(fixture)).values())
    target={g:hw_mults(target_chars((g+1)//2,F)[0]) for g in (13,17,21,25)}
    typed={tuple(x['doubled_highest_weight']):x for x in snap['tested_types']}
    result=[]
    for dr in runs:
        f=dr/'receipt.json'; raw=dr/'blocks.npz'
        x=read(f)
        assert x['blocks_sha256']==sha(raw) and x['input_sha256']['clifford']==sha(fixture)
        M=np.load(raw)
        w=tuple(x['doubled_weight'])
        b=typed[w]
        p=x['prime']
        unit=b['unit_rank_ceiling']
        assert b['unit_rank_exact'] and unit+b['positive_tile_rank_upper_bound']<=target[13][w]
        avail=tuple(sorted(map(int,x['target_rows_by_grade'])))
        assert avail in ((13,17),(13,17,21),(13,17,21,25))
        options={z['source_grade']:z['capacity'] for z in b['higher_source_options']}
        total=b['positive_tile_rank_upper_bound']
        results={}
        last_upper=last_lower=0
        slices={}
        for g in (13,17,21,25,29,33):
            cap=min(total,sum(v for h,v in options.items() if h<=g))
            if g in avail:
                cols=[h for h in reversed(avail) if h<=g]
                rows=list(reversed(avail))
                P=np.block([[M[f'projected_{r}_{h}'] for h in cols] for r in rows])
                bcols=rref(P,p)[1]
                brows=rref(P[:,bcols].T,p)[1]
                R=len(bcols)
                assert R==x['rank_lower_bounds_by_receiving_and_source_grade'][f'13,{g}']
                if R:
                    D=det_mod(P[np.ix_(brows,bcols)],p)
                    assert D
                else:D=None
                base=unit+sum(target[k].get(w,0) for k in avail if 17<=k<=g)
                lower=R-base
                assert 0<=last_lower<=lower<=cap
                results[g]=dict(stacked_rank_modular=R,base_unit_rank=base,positive_rank_interval=[lower,cap],
                                matrix_minor_rows=brows,matrix_minor_columns=bcols,minor_determinant=D)
            else:
                lower=last_lower
            if g!=13:
                slices[g]=[max(0,lower-last_upper),min(cap-last_lower,options.get(g,0))]
            last_lower,last_upper=lower,cap
        assert results[13]['positive_rank_interval']==[0,0]
        resolved=all(i[0]==i[1] for i in slices.values())
        assert all(0<=a<=b for a,b in slices.values())
        result.append(dict(doubled_highest_weight=w,prime=p,source_receipt_sha256=sha(f),operand_sha256=sha(raw),
                           rank_by_cutoff=results,incoming_tile_intervals=slices,positive_grade13_row_exact=resolved,
                           grade13_positive_rank_bound_regular_PBW=[256*b['irrep_dimension']*q for q in (last_lower,last_upper)]))
    assert len({tuple(q['doubled_highest_weight']) for q in result})==len(result)
    return dict(schema='11d-frozen-grade13-weighted-prefixes-v1',structure_sha256=sha(structure),
                results=result,exact_weighted_types=sum(z['positive_grade13_row_exact'] for z in result),
                verified_positive_rank_lower_bound_regular_PBW=sum(z['grade13_positive_rank_bound_regular_PBW'][0]
                                                                   for z in result))


if __name__=='__main__':
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('root',type=Path)
    t.add_argument('structure',type=Path)
    t.add_argument('runs',type=Path,nargs='+')
    print(json.dumps(verify(**vars(t.parse_args())),indent=2,sort_keys=True))
