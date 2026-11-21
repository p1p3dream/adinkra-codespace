#!/usr/bin/env python3
"""Seal the literal origin flux witness and verify the all-base W² left inverse."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

from verify_primitive_curvature_local_resolution import clifford, scaled, axpy


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def verify_W2(gamma):
    W=lambda x:clifford(gamma,x,True)
    T=lambda x:clifford(gamma,x,False)

    def components(x):
        u=scaled(T(T(x)),Q(1,220))
        z=T(x)
        axpy(z,W(u),-20)
        v=scaled(z,Q(1,9))
        rest=dict(x)
        axpy(rest,W(v),-1)
        axpy(rest,W(W(u)),-1)
        assert not T(rest) and not T(v)
        return rest,W(v),W(W(u))

    checked=0
    for a,b in combinations(range(11),2):
        for s in range(32):
            x={((1<<a)|(1<<b),s):1}
            y=T(T(W(W(x))))
            decomp=components(x)
            expect={}
            for u,lam in zip(decomp,(84,336,864),strict=True):
                axpy(expect,u,lam)
            assert expect==y
            ret={}
            for u,lam in zip(components(y),(84,336,864),strict=True):
                axpy(ret,u,Q(1,lam))
            assert ret==x
            checked+=1
    return checked


def physical_jet_dims(n):
    def p(d):
        return comb(d+10,10) if d>=0 else 0
    def q(d):
        return (66*p(d)-11*p(d-1),165*p(d)-55*p(d-1)+11*p(d-2)-p(d-3),
                352*p(d)-32*p(d-1))
    b=q(n-1)
    a=q(n-2)
    return {'momentum_nilpotence_order':n,
            'ordinary_Euler_kernel_mod_specialized_gauge':[a[0]+b[0],a[1]+b[1],b[2]],
            'ordinary_curvature_image_of_Euler_kernel':[0,a[1],0],
            'curvature_image_with_unchanged_descendant_on_regular_PBW_jet':[0,a[1],0],
            'descendant_restricts_nonzero_fourform_to_the_exterior_socle':True}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ('results','replay','output'):
        ap.add_argument(n,type=Path)
    args=ap.parse_args()
    r=args.results
    p=args.replay
    c=r/'post-hook-physical-x5-full-joint-77-20261119'/'B5-10001-correction'
    s=c/'ordinary-null-weyl-77/full-direct-joint-77/generic-trace-deflation/spacelike'
    paths={
        'original_raw_sources':c/'cuda-uncompressed-replay/sealed-with-benchmark.json',
        'full_chart_route':s/'plan/sealed-plan.json',
        'literal_null_fourform':c/'ordinary-weyl-candidate/ordinary-g4-null/proof/sealed.json',
        'literal_Weyl':c/'ordinary-weyl-candidate/sealed.json',
        'null_metric_scale':c/'null-scale/sealed.json',
        'gamma':r/'physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json',
        'ordinary_target_chart_normalizations':r/'physical-component-curvature-quotient-20261119/chart-checks.json',
    }
    src=load(paths['original_raw_sources'])
    route=load(paths['full_chart_route'])
    assert route['p_squared']==1 and route['chart']==[1,1]+[0]*9
    inputs={Path(name).name:h for h,name in
            (l.split(maxsplit=1) for l in (p/'inputs.sha256').read_text().splitlines())}
    for col in src['sources']:
        assert inputs[f'exact-source-column-{col["column"]:02}.bin']==col['raw_sha256']
    assert inputs['tables.bin']==src['normalized_tables_sha256']==route['clifford_table_sha256']
    for k in ('null','space'):
        n=f'full-{k}.txt'
        assert inputs[n]==route['full_chart_routes'][k]['route_sha256']==digest(p/n)
    primes=(1073741783,1073741723,1073741719)
    all_rows=[]
    for prime in primes:
        z=load(p/f'normal-{prime}.jsonl')
        assert (z['prime'],z['chart_B5_p1'],z['ordinal'],z['literal_g4'],z['errors'])==(prime,1,0,True,0)
        assert z['routes']==route['full_chart_routes']['space']['routes']
        assert [(b['exterior_degree'],b['momentum_degree'],b['nonzero']) for b in z['bands']]==[
            (15,3,108108),(13,4,153868),(11,5,86372),(9,6,20020)]
        all_rows.append(z)
    lead=all_rows[0]['bands'][0]['first']
    assert all(f['bands'][0]['first']==lead for f in all_rows)
    assert lead=={'source_spinor':0,'mask':8355331,'residue':[199296,0]}
    u=load(p/'mutation-leading.jsonl')
    assert u['errors']==0 and u['bands'][0]!=all_rows[0]['bands'][0]
    original=(p/'full-space.txt').read_text().splitlines()
    changed=(p/'mutation-leading.txt').read_text().splitlines()
    (orig,mutated),=([a.split(),b.split()] for a,b in zip(original,changed,strict=True) if a!=b)
    assert orig[:-4]==mutated[:-4] and int(orig[-5]).bit_count()==3
    assert mutated[-4:]==[str(-int(orig[-4])),orig[-3],str(-int(orig[-2])),orig[-1]]
    regression=load(p/'default-scalar-division-regression.jsonl')
    assert regression['routes']==all_rows[0]['routes'] and regression['errors']==0
    assert regression['leading_residual']==0 and regression['chart_B5_p1']==1
    m=lead['mask']
    v=((1<<32)-1)^m
    assert m.bit_count()==15 and v.bit_count()==17 and (m&1) and not (v&1)
    sign=(-1)**sum((v&((1<<j)-1)).bit_count() for j in range(32) if m&(1<<j))
    assert load(paths['literal_Weyl'])['ordinary_highest_Weyl_zero_in_characteristic_zero']
    assert load(paths['null_metric_scale'])['independent_scale_needed_on_null'] is False
    null=load(paths['literal_null_fourform'])
    assert null['proved_zero_on_reference_null_G4_highest_row']
    assert null['normalized_null_momentum_B5']==[1]+[0]*10
    n=verify_W2(load(paths['gamma'])['gamma_columns'])
    assert n==1760
    euler=load(paths['ordinary_target_chart_normalizations'])
    assert all(z['ordinary_euler_kernel_mod_gauge']==[0,0,0] for z in euler['chart_checks'] if z['p_squared'])
    out={'schema':'11d-corrected-77-line-origin-flux-and-mass-shell-base-change-v1',
         'full_chart_literal_G4':all_rows,'one_leading_route_sign_flip':u,
         'mutated_readout_sha256':digest(p/'mutation-leading.txt'),
         'default_scalar_division_regression_sha256':digest(p/'default-scalar-division-regression.jsonl'),
         'replay_input_sha256':inputs,'prior_evidence_sha256':{k:digest(v) for k,v in paths.items()},
         'literal_origin_witness':{
            'coefficient_ring':'Q(i)[t]/(t^4) with p=t n, B5 coordinates n0=n1=1',
            'source_charge_normalized_spinor':0,'source_exterior_mask':v,'source_exterior_degree':17,
            'nonzero_scalar_symbol_degree':18,'G4_origin_output_mask':(1<<32)-1,
            'G4_order':3,'G4_projection_residue_after_source_product':[sign*lead['residue'][0],0],
            'G4_residue_is_in_the_published_plan_normalization':True,
            'Rarita_minimum_momentum_degree_by_weight':4,
            'gravitino_potential_minimum_momentum_degree_by_weight':3,
            'ordinary_Riemann_zero_with_polynomial_conformal_compensation':True,
            'curvature_systems_verified_by_filtration':[
                'ordinary Einstein, Maxwell and Rarita Euler rows',
                'unchanged curvature-level four-form descendant',
                'gauge-invariant metric derivative selector',
                'curled reverse gravitino equation in metric gradient gauge'],
            'uncurled_reverse_gravitino_and_full_origin_physical_module_not_claimed':True},
         'arbitrary_base_change_with_exact_p_squared_zero':{
            'canonical_completed_G4_is_divisible_by_p_squared':True,
            'W_squared_constant_split_injective_columns':n,
            'T_squared_W_squared_spectral_values':[84,336,864],
            'ordinary_curvatures_vanish_if_the_unchanged_descendant_is_imposed':True},
         'independent_ordinary_target_m_adic_jets':[physical_jet_dims(j) for j in range(1,7)],
         'scope':'Fixed canonically compensated 77-column line. An unsaturated origin-supported curvature witness is not a propagating mode, does not survive exact mass-shell base change and is not a completion of frozen off-shell F,K.'}
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(f'W² split injection on {n} columns; literal origin flux witness at exterior mask {v:#010x}')


if __name__=='__main__':
    main()
