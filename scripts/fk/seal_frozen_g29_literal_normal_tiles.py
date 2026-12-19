#!/usr/bin/env python3
"""Bind actual literal grade-29 GPU ranks to additional full-source Smith tiles."""

import argparse
from collections import Counter
import json
from math import comb
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import V, S, actual_fock, exterior, orbit, prodchar
from verify_descendant_prolongation_certificate import sha


def verify(results, rank_paths):
    root = results/'physical-dual-typed-first-local-gauge-20261119'
    base = results/'physical-fk-pure-primitive-source-20261119'
    inputs = dict(clifford=base/'null-clifford-section-complete-fixture.json',
                  metric=base/'null-metric-clifford-fixture.json', plan=base/'strict-A3-formal-plan.bin')
    dependencies = dict(first=root/'frozen-source-first-weighted-normal-tiles.json',
                        strict=root/'frozen-strict-normal-elementary-divisors.json',
                        g25=root/'frozen-null-grade25-complete-ordinary-kernel.json',
                        null_flat=root/'frozen-flat-A3-null-complete-kernel.json')
    hashes = {k:sha(v) for k,v in inputs.items()}
    fock = Counter(actual_fock(json.loads(inputs['clifford'].read_text())).values())
    sources = prodchar(prodchar(Counter(S),exterior(S,3)),fock)
    target = prodchar(prodchar(exterior(V,2),Counter(S))+exterior(V,3)+Counter(V),fock)
    expected = {w for w in target if w[0]>=w[1]>=w[2]>=w[3]>=0}
    assert len(expected)==34 and target.total()==669*256 and sources.total()==8960*256
    reports = [json.loads(path.read_text()) for path in rank_paths]
    assert [r['prime'] for r in reports] in ([257], [257,509])
    for r in reports:
        assert r['inputs']==hashes and len(r['blocks'])==len(expected)
        assert {tuple(b['doubled_weight']) for b in r['blocks']}==expected
        assert sum(b['orbit']*b['rank_lower_bound'] for b in r['blocks'])==target.total()
        for b in r['blocks']:
            w=tuple(b['doubled_weight'])
            assert len(orbit(w))==b['orbit']
            assert all(sources[z]==b['source_columns'] and target[z]==b['target_rows'] for z in orbit(w))
            assert b['projection_rows']==b['target_rows']==b['rank_lower_bound']
            assert len(b['gpu'])==1
            a,=b['gpu']
            assert (a['rows'],a['columns'],a['prime'],a['rank'])==(target[w],sources[w],r['prime'],target[w])
    first,strict,g25,null_flat=[json.loads(f.read_text()) for f in dependencies.values()]
    assert strict['normal_exponent_two_or_higher_multiplicity']==0
    assert first['precursor_grade31_exact_rank']==81*65536
    assert first['exact_exponent_one_multiplicity_by_tile']['31_to_27']==36*65536
    flat29=first['independent_strict_target_capacities_and_actual_source_parity']['29']['strict_flat_A3_subspace_per_active_coefficient']
    assert flat29==441
    h25=45*comb(16,13)+9*comb(16,14)+comb(16,15)
    a25=36*comb(16,13)+93*comb(16,14)+36*comb(16,15)
    flat25=36*comb(16,13)-15232
    assert flat25==null_flat['C_kernel_counts_per_active_coefficient']['13']
    assert (h25+a25-flat25)*256==g25['exact_curvature_rank']==13635584
    unit25=g25['exact_curvature_rank']*256
    unit29=first['unit_grade29_rank_on_regular_PBW']
    exponent1=flat29*65536
    assert (unit25,unit29,exponent1)==(3490709504,62717952,28901376)
    return dict(schema='11d-frozen-source-grade29-literal-and-weighted-normal-v1',
                input_sha256={**hashes,**{k:sha(v) for k,v in dependencies.items()}},
                gpu_rank_reports_sha256={str(r['prime']):sha(p) for p,r in zip(rank_paths,reports,strict=True)},
                blocks_per_prime=len(expected), literal_matter_rank_minimal_active_column=target.total(),
                literal_grade29_precursor_rank_on_regular_PBW=(729+669)*65536,
                grade25_strict_capacity_per_active_coefficient={'metric':h25,'literal_matter':a25,'flat_matter':flat25},
                exponent_one_tile_29_to_25=exponent1, exponent_two_tiles={'35_to_27':0,'33_to_25':0},
                weighted_prefixes=dict(beta_minus28_alpha_minus36=first['settled_rank_prefix_beta_minus28_alpha_minus32'],
                                       beta_minus26_alpha_minus26=unit25,
                                       beta_minus26_alpha_minus30=unit25+unit29+exponent1,
                                       beta_minus26_alpha_minus34=unit25+unit29+exponent1),
                scope='Literal metric-flat high-frame grade-29 matter image, full grade-29 precursor and leading ordinary source Smith tiles only.')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('gpu_ranks',type=Path,nargs='+')
    args=ap.parse_args()
    print(json.dumps(verify(args.results,args.gpu_ranks),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
