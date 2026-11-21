#!/usr/bin/env python3
"""Bind the exact grade gates for mixed frame and scale on uniform origin jets."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();r=a.root
    d=r/'physical-fk-pure-primitive-source-20261119'
    v=r/'physical-dual-typed-first-local-gauge-20261119'
    c=r/'physical-component-curvature-quotient-20261119'
    files=dict(plan=d/'strict-A3-formal-plan.bin',plan_layout=d/'strict-A3-formal-plan.json',
               ordinary=c/'chart-checks.json',metric_response=c/'metric-selector-forces-Einstein-smooth-null.json',
               weights=v/'frozen-null-generator-line-lifts-20261119.json',
               fixed77=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
               earlier_uniform_euler=r/'physical-fk-corrected-line-origin-flux-20261119/sealed.json',
               cubic_controls=r/'physical-fk-frozen-cubic-scale-parity-complete-20261120/sealed.json')
    fp={k:sha256(v.read_bytes()).hexdigest() for k,v in files.items()}
    data={k:json.loads(v.read_bytes()) for k,v in files.items() if k!='plan'}
    assert fp['plan']==data['plan_layout']['plan_sha256']==data['weights']['input_sha256']['plan']
    order={}
    body=files['plan'].read_bytes()
    assert body[:8]==b'FKSTRA31'
    for term in struct.iter_unpack('<7i',body[12:]):
        kind=term[1]
        order[kind]=order.get(kind,0)+1
        assert ((kind==0 and term[5]==11) or (kind==1 and 0<=term[5]<11)
                or (kind==2 and term[4]==term[5]==11))
    assert order=={0:44550,1:990,2:165}
    assert data['plan_layout']['operator_words']==[
        '(Gamma_K C)_{d e} (Gamma_L C)_{f s} D_d D_e D_f H_dual[v,s]',
        '(i/2) p_axis (Gamma_L C)_{f s} D_f H_dual[v,s]',
        '(Gamma_K C)_{d s} D_d D_s Psi']
    assert data['fixed77']['construction']['ordinary_null_original_character_degree']==16
    w=data['weights']['literal_curvature_weight_increments']
    assert [w['H'][x] for x in ('Einstein','Maxwell','Rarita')]==[5,5,6]
    assert [w['scale'][x] for x in ('Einstein','Maxwell','Rarita')]==[4,4,5]
    F=12
    metric_frame=F+w['H']['Einstein']-4
    A3_frame=F+w['H']['Maxwell']-2
    assert (metric_frame,A3_frame)==(13,15)
    assert data['ordinary']['chart_checks'][0]['ordinary_euler_kernel_mod_gauge']==[0,0,0]
    assert data['ordinary']['chart_checks'][0]['ordinary_euler_ranks']==[55,120,320]
    assert data['metric_response']['pure_Rarita_gauge_response_is_metric_gradient_polynomial_checks']==11264

    # PBW count after k contractions: source d + two charges - 2k.
    # A four-form curl adds one momentum, and each contraction adds one.
    routes=[{'input_PBW_degree':d,'contractions':k,'minimum_extra_momentum':1+k}
            for d in range(33) for k in range(3) if d+2-2*k==32]
    assert routes==[{'input_PBW_degree':30,'contractions':0,'minimum_extra_momentum':1},
                    {'input_PBW_degree':32,'contractions':1,'minimum_extra_momentum':2}]
    # Uniform truncation grade gates, as deficits measured down from N.
    # h and psi must be actual gauge in interior degrees, before truncation.
    cases=[]
    for N in (2,3,4,5,10,41):
        interior_h=[j for j in range(N) if j+2<N]
        interior_psi=[j for j in range(N) if j+1<N]
        critical=N-2
        assert critical in interior_psi
        assert not interior_h or interior_h[-1]==critical-1
        for v0 in range(N):
            for rr in routes:
                if v0+rr['minimum_extra_momentum']!=N-1:
                    continue
                if rr['contractions']:
                    assert v0 in interior_h
                else:
                    assert v0==critical
        cases.append(dict(order=N,metric_last_polynomial_gauge_degree=N-3,
                          gravitino_last_polynomial_gauge_degree=N-2,
                          G4_possible_momentum_degree_before_uncurled_test=N-1))
    out=dict(schema='11d-corrected-fixed77-mixed-uniform-origin-no-curvature-v1',input_sha256=fp,
             fixed_frame_maximum_Weyl_degrees={'H':F,'metric':metric_frame,'A3':A3_frame},
             top_G4_scale_routes=routes,grade_controls=cases,
             no_curvature_on_all_uniform_origin_jets=True,
             scale_PBW_parity_requirement='none',independent_scale_restriction='none',
             scope='Fixed 77 columns, arbitrary central coefficients and independent scale, ordinary Euler, unchanged descendant and first uncurled metric gauge-image law; uniform momentum ideals m^N. Does not identify flat potential classes, nonuniform mixed origin solutions, or construct frozen K.')
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('No mixed frame-and-scale curvature on any uniform origin jet.')


if __name__=='__main__':
    main()
