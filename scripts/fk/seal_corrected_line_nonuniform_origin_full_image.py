#!/usr/bin/env python3
"""Classify the actual ordinary curvature and potential image on the length-24 jet."""

import argparse
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,product
import json
from pathlib import Path

from seal_corrected_line_nonuniform_origin_survivor import N_DIRECTION,ell,h
from solve_descendant_global_origin import reduce_row
from solve_descendant_prolongations import add,echelon


N=11
BLOCKS=((0,1,10),*((i,) for i in range(2,10)))


def wedge(a,s):
    if a in s:
        return None
    return tuple(sorted((a,*s))),(-1)**sum(i<a for i in s)


def C(k,a,j):
    return ell(tuple(sorted((k,a,j))))


def gauge(j,F):
    out={}
    for a in range(N):
        v=wedge(a,F)
        if v is None:
            continue
        t,s=v
        for k in range(N):
            add(out,(k,t),Q(s*C(k,a,j)))
    return out


def curl(row):
    out={}
    for (k,F),v in row.items():
        z=wedge(k,F)
        if z is not None:
            t,s=z
            add(out,t,s*v)
    return out


def q_form(F):
    return {(0,F):Q(1),(1,F):Q(1)}


def q_n_form(F):
    out={}
    for j in (0,1):
        z=wedge(j,F)
        if z is not None:
            t,s=z
            for k,v in q_form(t).items():
                add(out,k,s*v)
    return out


def character_check():
    triples=[sum(1<<a for a in x) for x in combinations(range(N),3)]
    signs=[x for x in range(1<<N) if x.bit_count()%2==0]
    chars={tuple((m&s).bit_count()%2 for s in signs) for m in triples}
    moves=[(1<<a)|(1<<b) for a,b in combinations(range(N),2)]
    seen={triples[0]}
    while (nxt:=seen|{m^d for m in seen for d in moves if (m^d).bit_count()==3})!=seen:
        seen=nxt
    assert len(chars)==len(triples)==len(seen)==165
    return dict(wedge_three_characters=len(chars),proper_signed_permutation_orbit_size=len(seen))


def verify(r):
    p=r/'physical-fk-corrected-line-nonuniform-origin-survivor-20261119/sealed.json'
    old=json.loads(p.read_text())
    assert old['base']['length']==24 and old['base']['hilbert_function']==[1,11,11,1]
    assert old['complete_pure_top_flux_image']['top_pure_flux_image_rank']==120
    groups={a:i for i,J in enumerate(BLOCKS) for a in J}
    assert len(groups)==N
    for k,a,j in product(range(N),repeat=3):
        if C(k,a,j):
            assert groups[k]==groups[a]==groups[j]
    # The quadratic class of q is exactly that of p0*p1, and both have
    # their only dual entries on v0 and v1.
    assert tuple(C(k,0,1) for k in range(N))==N_DIRECTION
    path=r/'post-hook-physical-x5-full-joint-77-20261119'/'B5-10001-correction'/'ordinary-null-weyl-77'/'full-direct-joint-77'/'generic-trace-deflation'/'trace'/'sealed.json'
    q=json.loads(path.read_text())['invariant_q']
    assert tuple(sum(Q(w)*C(k,a,b) for a,b,w in q) for k in range(N))==N_DIRECTION

    forms=list(combinations(range(N),3))
    gauge_columns=[gauge(j,F) for j in range(N) for F in combinations(range(N),2)]
    assert all(not curl(x) for x in gauge_columns)
    K=echelon(gauge_columns)
    assert len(K)==495
    all_curl=echelon(curl({(i,F):Q(1)}) for i in range(N) for F in forms)
    assert len(all_curl)==330
    q_columns=[q_form(F) for F in forms]
    G=echelon(curl(x) for x in q_columns)
    assert len(G)==120
    lifted=echelon(reduce_row(x,K) for x in q_columns)
    assert len(lifted)==156
    flat=[q_n_form(F) for F in combinations(range(1,N),2)]
    assert len(flat)==45 and all(not curl(x) for x in flat)
    f=echelon(reduce_row(x,K) for x in flat)
    assert len(f)==36
    for j in range(2,N):
        # q n wedge e1 wedge ej = p wedge (p1 e1 wedge ej).
        assert q_n_form((1,j))==gauge(1,(1,j))
    nontrivial=[q_n_form(F) for F in combinations(range(2,N),2)]
    assert len(nontrivial)==len(echelon(reduce_row(x,K) for x in nontrivial))==36
    return dict(schema='11d-corrected-line-complete-nonuniform-origin-image-v1',input_sha256={'initial_witness':h(p),'invariant_quadric':h(path)},
        base={'length':24,'independent_cubic_blocks':BLOCKS,'p_degree_2_ordinary_three_form_slots':1815},
        actual_degree_two_target={'degree_1_form_gauge_parameters':len(gauge_columns),'rank_K':len(K),
            'rank_standard_four_form_curl':len(all_curl),'potential_quotient_dimension':1320,'curvature_flat_quotient_dimension':990},
        corrected_family={'metric_and_spinor_potential_actual_gauge':True,'complete_curvature_image_dimension':120,
            'top_3form_constant_coefficient_image_rank':165,
            'full_potential_image_dimension_with_uncurled_3form_modulo_actual_target_gauge':156,
            'additional_flat_3form_potential_classes':36,
            'flat_independent_pair_indices':list(combinations(range(2,N),2)),
            'actual_gauge_preimage_for_each_of_nine_killed_forms':{'j':list(range(2,N)),'gauge_parameter':'p_1 e^1 wedge e^j'}},
        covariance_rank_seed=character_check(),
        scope='Fixed corrected line over this explicit length-24 base. Complete image of ordinary curvatures; the complete image of potential classes additionally uses uncurled A3. Neither a full source gauge lift nor a propagating degree-of-freedom count.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    a=p.parse_args()
    print(json.dumps(verify(a.results),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
