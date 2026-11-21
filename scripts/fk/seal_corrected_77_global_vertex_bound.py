#!/usr/bin/env python3
"""Bind the null minor, homogeneous weights and global vertex annihilator bound."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from verify_physical_flat_normal_carrier_bound import weyl_dim


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args(); r=a.root
    direct=r/'post-hook-physical-x5-full-joint-77-20261119/B5-10001-correction/ordinary-null-weyl-77'
    v=r/'physical-dual-typed-first-local-gauge-20261119'
    files=dict(normal=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
               joint=r/'physical-fk-frozen-global-pure-scale-kernel-20261120/sealed.json',
               witness=direct/'full-direct-joint-77/no-arbitrary-scale-completion/sealed.json',
               weights=v/'frozen-null-generator-line-lifts-20261119.json',
               ordinary_euler=r/'physical-fk-ordinary-target-base-change-20261120/sealed.json',
               trace_deflation=direct/'full-direct-joint-77/generic-trace-deflation/trace/sealed.json',
               source_gauges=r/'physical-fk-scalar-source-origin-20261119/sealed.json')
    sha={k:sha256(x.read_bytes()).hexdigest() for k,x in files.items()}
    d={k:json.loads(x.read_bytes()) for k,x in files.items()}
    normal=d['normal']; t=normal['construction']
    assert normal['input_sha256']['literal_frame_no_scale']==sha['witness']
    assert normal['input_sha256']['trace']==sha['trace_deflation']
    assert normal['input_sha256']['source_gauge_module']==sha['source_gauges']
    assert d['joint']['input_sha256']['scalar_source']==sha['source_gauges']
    assert t['trace_source_columns']==[15,17,19,21] and len(t['unit_source_columns'])==72
    assert all(d['trace_deflation']['source_columns'][str(j)]['same_exact_factor_across_all_pairs']
               for j in t['trace_source_columns'])
    assert normal['characteristic_zero_null_rank_by_independent_character']=={
        'ordinary_unit_columns':72,'four_deflated_trace_columns':4}
    assert d['witness']['frame_four_form_zero_on_pinned_null_fibre']
    assert Fraction(d['witness']['frame_Rarita_witness']['coefficient'])==Fraction(2816,3)
    ei=normal['smooth_normal_full_physical_operator_test']
    assert ei['conformal_extra_scale_Einstein_normal_component']==['9']*3
    assert ei['arbitrary_scale_forced_to_canonical_by_Einstein']
    wt=d['weights']['literal_curvature_weight_increments']
    assert wt=={'H':{'Einstein':5,'Maxwell':5,'Rarita':6},
                'scale':{'Einstein':4,'Maxwell':4,'Rarita':5}}
    assert [t['ordinary_null_original_character_degree'],t['deflated_null_character_degree']]==[16,12]
    assert d['ordinary_euler']['combined_exactness_depth']['through_bianchi_curvatures']==5

    # Give D weight 1 and p weight 2. The conformal elimination multiplies
    # the pair by a^2, a a linear null chart form, introducing weight 4.
    # Each gauge arrow has one D. The full descendant differentiates G4
    # once, or takes the Rarita curl with the constant Clifford wedge.
    original=16; trace=12; clear=4
    row_weights={}
    for k,w in [('original',original),('trace',trace)]:
        base={key:w+clear+inc for key,inc in wt['H'].items()}
        assert base['Maxwell']+1==base['Rarita']
        row_weights[k]={'gauge_Riemann':base['Einstein']+1,
                        'gauge_four_form':base['Maxwell']+1,
                        'gauge_Rarita':base['Rarita']+1,
                        'descendant':base['Maxwell']+1}
    bound = {k:max(x.values())//2 for k,x in row_weights.items()}
    assert bound=={'original':13,'trace':11}
    dmax=(len(t['unit_source_columns'])+1)*bound['original']+len(t['trace_source_columns'])*bound['trace']
    assert dmax==993
    # Weight d e1 on B5 is the harmonic quotient in degree d: the Weyl
    # dimension agrees with that quotient's dimension. The proof uses the
    # orbit of any nonzero class, not just the orbit of a null power.
    for n in range(dmax+3):
        dim=comb(n+10,10)-(comb(n+8,10) if n>=2 else 0)
        assert weyl_dim((2*n,0,0,0,0),True)==dim
    out=dict(schema='11d-corrected-77-arbitrary-base-physical-vertex-bound-v1',input_sha256=sha,
             deflated_null_rank_with_Einstein_elimination_and_descendant=77,
             prescribed_frame_coefficients='73 of homogeneous weight sixteen; four q-deflated of weight twelve',
             equation_row_weights=row_weights,determinant_momentum_degree_upper_bound=dmax,
             scale_elimination_extra_momentum_degree=2,
             curvature_annihilators={'q':1,'momentum_ideal_power':dmax+2},
             independent_harmonic_dimension_checks=dmax+3,
             scope='Uniform upper bound on physical curvature from fixed corrected 77 central coefficients plus an unrestricted scale row. Arbitrary central coefficient modules; scalar-preserving descent, frozen descendant and ordinary Euler imposed. No claim that the bound is sharp or that all origin-supported fields vanish.')
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Uniform corrected-77 physical curvature bound: q and m^995.')


if __name__=='__main__':
    main()
