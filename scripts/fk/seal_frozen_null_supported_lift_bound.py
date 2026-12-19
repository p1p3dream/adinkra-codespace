#!/usr/bin/env python3
"""Refine the frozen vertex image bound using the support of the literal lift."""
import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_equivariant_split import signed_matrix
from verify_frozen_null_refined_lift_bound import check_spin_transport, check_vector_transport


def verify_transverse_factor(cl):
    g=[signed_matrix(x) for x in cl['gamma_columns']]
    C=signed_matrix(cl['C_inverse_columns'])
    assert np.array_equal(C.T,-C)
    p=g[0]+g[1]
    n2=-g[0]+g[1]
    B=np.array(cl['D_bracket_imaginary_coefficients'],dtype=np.int64)
    assert np.array_equal(B,-C@p)
    assert np.array_equal(B,np.diag([2]*16+[0]*16))
    plus=np.diag([0]*16+[4]*16)
    minus=np.diag([4]*16+[0]*16)
    assert np.array_equal(p@n2,plus) and np.array_equal(n2@p,minus)
    controls=0
    for i in range(11):
        for j in range(i):
            L=g[i]@g[j]
            assert not (L.T@C+C@L).any()
            controls+=1
    R=slice(16,32); A=slice(0,16)
    J=n2[A,R]
    assert not n2[R,:].any() and not n2[:,A].any()
    assert np.array_equal(J@p[R,A],4*np.eye(16,dtype=np.int64))
    Z=[g[i][A,A] for i in range(2,11)]
    for i in range(2,11):
        assert not g[i][A,R].any() and not g[i][R,A].any()
        assert np.array_equal((g[i]@n2)[A,R],Z[i-2]@J)
    I=np.eye(16,dtype=np.int64)
    for i,a in enumerate(Z):
        for j,b in enumerate(Z):
            assert np.array_equal(a@b+b@a,2*int(i==j)*I)
    # Independent modular rank at a nonzero null transverse direction.
    prime=257
    xi=16
    assert xi*xi%prime==prime-1
    x=(Z[0]+xi*Z[1])%prime
    assert not ((x@x)%prime).any()
    y=(Z[0]-xi*Z[1])%prime
    assert np.array_equal((x@y+y@x)%prime,4*I)
    z=x.copy(); rank=0
    for j in range(16):
        piv=next((i for i in range(rank,16) if z[i,j]),None)
        if piv is None:continue
        z[[rank,piv]]=z[[piv,rank]]
        z[rank]=(z[rank]*pow(int(z[rank,j]),-1,prime))%prime
        for i in range(rank+1,16):
            z[i]=(z[i]-z[i,j]*z[rank])%prime
        rank+=1
    assert rank==8
    # Z(v)^2=(v^2)I over k[v]: a polynomial inverse of v^2 Z^-1,
    # and determinant valuation 8, give eight simple factors over (v^2).
    return dict(reference_radical_is_plus_boost_space=True,
                active_and_radical_dimensions=[16,16], spin_charge_invariance_pairs=controls,
                transverse_Clifford_identity_axis_pairs=len(Z)**2,
                finite_field_null_transverse_rank=rank,
                transverse_Clifford_Smith_at_v_squared=dict(unit=8,v_squared=8),
                minor_divisibility_exponent=[max(0,s-8) for s in range(17)])


def verify(root):
    base=root/'physical-dual-typed-first-local-gauge-20261119'
    paths={
        'previous_refined_bound':base/'frozen-null-refined-lift-bound.json',
        'literal_null_lift':base/'frozen-full-null-physical-lift-typed-20261119.json',
        'right_module':base/'frozen-physical-null-radical-extension.json',
        'clifford':root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json',
    }
    x={k:json.loads(v.read_text()) for k,v in paths.items()}
    d={k:sha(v) for k,v in paths.items()}
    assert x['previous_refined_bound']['finite_vertex_defect_annihilated_by_momentum_ideal_power']==18
    f=x['literal_null_lift']
    assert f['scale']==0 and f['input_sha256']['clifford']==d['clifford']
    assert f['metric_top_matches_physical'] and f['A3_and_Rarita_top_outputs_exact_physical_classes']
    assert f['closed_primitive_curvature_zero_by_physical_descendant_identity']
    r=x['right_module']
    assert r['input_sha256']['full_lift']==d['literal_null_lift']
    assert r['physical_simple_right_active_module_dimension']==256
    rs=[f['matter_input']['radical_degree'],f['metric_input']['radical_degree']]
    assert rs==[15,16]
    weights={}
    for r0 in rs:
        exp=[r0-j-2*s+2*max(0,s-8) for j in range(17)
             for s in range(min(r0,16-j)+1)]
        weights[r0]=min(exp)
    assert weights=={15:-9,16:-8}
    spin=check_spin_transport(x['clifford'])
    vect=check_vector_transport()
    fw=-min(weights.values())+3
    inv=spin['all_spinor_exterior_pole_upper_bound_in_t']+2*vect['all_vector_exterior_power_pole_upper_bound_in_a']
    bound=(fw+inv)//2
    assert fw==12 and inv==18 and bound==15
    vals=[2*j*(11+2*(bound-2*j)+2*(j-1)) for j in range(1,bound//2+1)]
    assert all(v>0 for v in vals)
    return dict(schema='11d-frozen-null-supported-lift-bound-v1',
                inputs_sha256=d,spin_transport=spin,vector_transport=vect,
                transverse_minor_factor=verify_transverse_factor(x['clifford']),
                minimum_forward_PBW_exponent_in_t_by_reference_radical_degree=weights,
                forward_source_pole_in_t=fw,inverse_fourform_pole_in_t=inv,
                chart_denominator_exponent_in_a=bound,
                finite_vertex_defect_annihilated_by_momentum_ideal_power=bound,
                homogeneous_null_chart_power_span_dimension=comb(bound+10,10)-comb(bound+8,10),
                apolar_harmonic_factors=vals,
                scope='Polynomial exact mass shell. Uses the known literal lift supported in radical degrees 15 and 16 and all its right-active translates. The vertex defect need not be nonzero.')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    b=a.parse_args()
    print(json.dumps(verify(b.results),indent=2,sort_keys=True))
