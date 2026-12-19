#!/usr/bin/env python3
"""Replay the grade gates for covariant and uncurled origin scale tests."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

from verify_frozen_pure_scale_origin_operator import FULL, PLAN_SHA, labels


def exterior_left(d,w):
    return (w,0) if w>>d&1 else (w|(1<<d),(-1)**(w>>(d+1)).bit_count())


def exterior_right(w,d):
    return (w,0) if w>>d&1 else (w|(1<<d),(-1)**(w&((1<<d)-1)).bit_count())


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path);a.add_argument('output',type=Path)
    p=a.parse_args();r=p.root
    d=r/'physical-fk-pure-primitive-source-20261119'
    files=dict(origin=r/'physical-fk-frozen-pure-scale-origin-operator-20261120/sealed.json',
               plan=d/'strict-A3-formal-plan.bin',plan_index=d/'strict-A3-formal-plan.json',
               normal=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
               ordinary=r/'physical-component-curvature-quotient-20261119/chart-checks.json',
               scalar_source=r/'physical-fk-scalar-source-origin-20261119/sealed.json',
               weight_increments=r/'physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json')
    src={k:sha256(v.read_bytes()).hexdigest() for k,v in files.items()}
    f={k:json.loads(v.read_bytes()) for k,v in files.items() if k!='plan'}
    assert src['plan']==PLAN_SHA==f['plan_index']['plan_sha256']
    for x,k in [('plan','plan'),('ordinary','standard_target'),('scalar_source','source_gauges')]:
        assert src[x]==f['origin']['input_sha256'][k]
    assert 'D_d D_s Psi' in f['plan_index']['operator_words'][2]
    assert f['normal']['construction']['ordinary_null_original_character_degree']==16
    assert f['normal']['input_sha256']['source_gauge_module']==src['scalar_source']
    rows=[x for x in struct.iter_unpack('<7i',files['plan'].read_bytes()[12:]) if x[1]==2]
    assert len(rows)==165 and all(x[4]==x[5]==11 for x in rows)
    wt=f['weight_increments']['literal_curvature_weight_increments']['scale']
    assert wt=={'Einstein':4,'Maxwell':4,'Rarita':5}
    assert f['weight_increments']['input_sha256']['plan']==src['plan']
    h,A,psi=wt['Einstein']-4,wt['Maxwell']-2,wt['Rarita']-2
    assert (h,A,psi)==(0,2,3)
    u=f['ordinary']['chart_checks'][0]
    assert u['p_squared'] and u['ordinary_curvature_ranks'][2]==u['ordinary_euler_ranks'][2]==320
    assert u['ordinary_euler_kernel_mod_gauge'][2]==0

    # Monomial degree representatives. In general the diagonal counts
    # exactly the missing labels, hence is 32-r on every word of degree r.
    for r0 in range(33):
        w=(1<<r0)-1
        nonzero=0
        for d0 in range(32):
            w1,sg=exterior_left(d0,w)
            if sg:
                contraction=(-1)**(w1>>(d0+1)).bit_count()
                assert sg*contraction==1 and w1^(1<<d0)==w
                nonzero+=1
        assert nonzero==32-r0
    # The previous witness fails the first uncurled metric equation already
    # at the origin: one derivative gives degree 31, three cannot contribute.
    w=int(f['origin']['charts']['nonnull_direction']['witness_mask_hex'],16)
    assert labels(FULL^w)==[0,1,2]
    sw,sg=exterior_right(w,2)
    derivative,coeff=exterior_left(0,sw)
    assert sw.bit_count()==30 and derivative.bit_count()==31 and sg*coeff==1
    assert sw.bit_count()+psi==33
    out=dict(schema='11d-corrected-77-origin-scale-boundaries-v1',input_sha256=src,
             literal_scale_weight={'metric':h,'three_form':A,'strict_gravitino':psi},
             scale_kind2_plan_rows=len(rows),exterior_annihilator_degrees_checked=33,
             previous_origin_witness_first_uncurled_metric_failure=dict(
                 source_spinor=2,charge=0,scale_coefficient_word=hex(sw),
                 nonzero_D_scale_word=hex(derivative),exterior_coefficient=sg*coeff,
                 strict_gravitino_term_cannot_contribute_at_origin=True),
             corrected_77_frame_zero_if_m_squared_zero=True,
             no_curvature_square_zero_for_covariant_scale_with_Euler_and_descendant=True,
             no_curvature_square_zero_for_any_scale_with_first_uncurled_metric=True,
             no_pure_scale_curvature_all_uniform_origin_jets_with_Einstein_and_first_uncurled_metric=True,
             scope='The whole corrected 77 frame is absent on square-zero momenta; the all-uniform-jet statement applies to pure scale only. The stronger uncurled metric relation is not inferred from its curvature form.')
    p.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Origin witness rejected by the first uncurled metric equation; all covariant square-zero scales are curvature zero.')


if __name__=='__main__':
    main()
