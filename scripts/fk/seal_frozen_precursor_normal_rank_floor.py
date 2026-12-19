#!/usr/bin/env python3
"""Give a whole-source normal torsion lower bound from exact null weight capacities."""

import argparse
from collections import Counter
from functools import lru_cache
import json
from math import comb
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import S,V,ZERO,actual_fock,exterior,prodchar,symmetric
from classify_frozen_g27_cartan_deficit import dimension
from frozen_spin9_extremal import hw_mults
from verify_descendant_prolongation_certificate import sha


@lru_cache(None)
def ext(i):
    return exterior(S,i) if 0 <= i <= 16 else Counter()


def char_dims(C):
    counts = Counter(hw_mults(C)) if C else Counter()
    assert all(n>0 for n in counts.values())
    assert sum(dimension(w)*n for w,n in counts.items()) == C.total()
    return counts


def evaluate(results):
    d = results/'physical-dual-typed-first-local-gauge-20261119'
    b = results/'physical-fk-pure-primitive-source-20261119'
    f = dict(clifford=b/'null-clifford-section-complete-fixture.json',
             generic=d/'frozen-timelike-literal-Cartan-v2-full-exact-rank.json',
             exact23=d/'frozen-null-grade23-complete-ordinary-kernel.json',
             exact25=d/'frozen-null-grade25-complete-ordinary-kernel.json',
             exact27=d/'frozen-null-grade27-complete-ordinary-kernel.json',
             strict_summand=d/'frozen-null-flat-source-all-grades-20261119'/'sealed.json')
    j = {k:json.loads(p.read_text()) for k,p in f.items()}
    generic, verify = j['generic']['joint_curvature_rank_interval_on_regular_PBW_module']
    assert generic==verify==924225306624 and j['generic']['all_joint_ranks_exact']
    strict = j['strict_summand']
    assert strict['strict_null_flat_matter_entirely_reached']
    strict_simple = strict['exact_strict_exponent_one_direct_summand']
    assert strict_simple==757202944

    F = Counter(actual_fock(j['clifford']).values())
    assert F.total()==256
    v,s,z = Counter(V),Counter(S),Counter({ZERO:1})
    h = prodchar(v,s)
    t2 = exterior(V,2)
    t3 = exterior(V,3)
    sym = symmetric(V,2)
    choose=lambda n: comb(16,n) if 0 <= n <= 16 else 0
    out={}
    tot = Counter()
    for r in range(-2,19):
        g=2*r-1
        a = prodchar(s,ext(r+1))+prodchar(h+z,ext(r))+prodchar(h,ext(r-1))+prodchar(s,ext(r-2))
        k = ext(r)+prodchar(v,ext(r-1))+ext(r-2)
        B = prodchar(sym+t2,ext(r))+prodchar(t3+v+v,ext(r+1))+prodchar(t2+z,ext(r+2))
        assert a.total()==16*choose(r+1)+145*choose(r)+144*choose(r-1)+16*choose(r-2)
        assert k.total()==choose(r)+9*choose(r-1)+choose(r-2)
        assert B.total()==81*choose(r)+102*choose(r+1)+37*choose(r+2)
        A,K,T = [char_dims(prodchar(X,F)) for X in (a,k,B)]
        assert all(A[w]>=n for w,n in K.items())
        n_src = (a.total()-k.total())*256
        n_tar = B.total()*256
        C = A-K
        missing = sorted((w,T[w]-C[w],dimension(w)*(T[w]-C[w])) for w in T if T[w]>C[w])
        cap = sum(dimension(w)*min(n,C[w]) for w,n in T.items())
        scalar = min(n_src,n_tar)
        assert cap <= scalar and n_tar-cap == sum(q[2] for q in missing)
        if g in (23,25,27):
            known=j[f'exact{g}']
            assert a.total()*256==known['full_frozen_source_dimension']
            assert k.total()*256==known['ordinary_vector_gauge_dimension']
            assert cap==n_tar and n_tar>=known['exact_curvature_rank']
        row = dict(source_dimension=a.total()*256, known_vector_gauge_dimension=k.total()*256,
                   precursor_target_dimension=n_tar, dimension_only_ceiling=scalar, spin9_ceiling=cap,
                   forced_target_codimension=n_tar-cap, extra_rank_loss_from_spin9=scalar-cap)
        if g in (11,13,15,17):
            row['target_multiplicity_shortfall_by_weight']=missing
        out[str(g)]=row
        tot.update({k:row[k] for k in ('source_dimension','known_vector_gauge_dimension',
                                      'precursor_target_dimension','dimension_only_ceiling','spin9_ceiling')})
    assert tot['source_dimension']==321*(1<<24)
    assert tot['known_vector_gauge_dimension']==11*(1<<24)
    assert tot['precursor_target_dimension']==220*(1<<24)
    assert [(g,out[str(g)]['extra_rank_loss_from_spin9']) for g in (11,13,15)] == [
        (11,896118),(13,5288673),(15,46332)]
    assert all(out[str(g)]['extra_rank_loss_from_spin9']==0 for g in range(-5,36,2) if g not in (11,13,15))
    assert out['15']['forced_target_codimension']==46332 and out['17']['forced_target_codimension']==0
    null_max = tot['spin9_ceiling']*256
    precursor_floor = generic-null_max
    ordinary_floor = precursor_floor+strict_simple
    assert (null_max,precursor_floor,ordinary_floor)==(824699759872,99525546752,100282749696)
    return dict(schema='11d-frozen-literal-precursor-normal-rank-floor-v1',
                scope='Smooth ordinary source, unchanged strict extraction, neither hook. Lower bounds, not an exact multiplicity at each exponent.',
                input_sha256={k:sha(p) for k,p in f.items()}, generic_precursor_and_curvature_rank=generic,
                dimension_only_literal_null_rank_ceiling=tot['dimension_only_ceiling']*256,
                literal_null_rank_ceiling=null_max, strict_normal_simple_direct_summand=strict_simple,
                precursor_positive_normal_factors_lower_bound=precursor_floor,
                ordinary_positive_normal_factors_lower_bound=ordinary_floor,
                graded_bounds_on_minimal_active_column=out)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    a=ap.parse_args()
    print(json.dumps(evaluate(a.results),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
