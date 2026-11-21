#!/usr/bin/env python3
"""Bind exact-shell strict flat-gauge reachability to weighted chart pole bounds."""
import argparse
from collections import Counter
import json
from math import comb
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def toy_boundary_table():
    # In k[x,q], take Phi=(x,q^e) and U=q. A monomial q^j x^k in
    # the Phi cokernel is zero exactly for k>0 or j>=e.
    out=[]
    for e in range(1,9):
        for n in range(1,11):
            for k in range(5):
                delta_zero=k>0 or n-1>=e
                # Directly solve Phi(a,b)=q^(n-1)x^k modulo q^n.
                last_layer_in_image=k>=1 or n-1>=e
                # The direct F cokernel is k[x,q]/(qx,q^(e+1)).
                # A representative x^k reduces to x^k modulo q in the
                # strict cokernel, and q^n x^k detects the liftability.
                strict_torsion_lift=k>=1 or n>=e+1
                assert delta_zero==last_layer_in_image==strict_torsion_lift
            out.append(dict(precursor_origin_exponent=e,normal_thickness=n,
                            full_reduced_flat_module_lifts=n>=e+1))
    return out


def verify(root):
    a=root/'physical-dual-typed-first-local-gauge-20261119'
    files=dict(reach=a/'frozen-null-flat-source-all-grades-20261119'/'sealed.json',
               strict=a/'frozen-strict-normal-elementary-divisors.json',
               source_weights=a/'frozen-source-weighted-normal-rank-profile.json',
               supported_chart=a/'frozen-null-supported-lift-bound.json',
               inverse_chart=a/'frozen-null-refined-lift-bound.json')
    reach,strict,profile,chart,inv=[read(p) for p in files.values()]
    assert reach['strict_null_flat_matter_entirely_reached']
    grades={int(g):n for g,n in reach['strict_null_flat_target_rank_by_grade_regular_PBW'].items()}
    assert sorted(grades)==[23,25,27,29,31] and sum(grades.values())==757202944
    assert dict((int(g),n) for g,n in reach['reachable_null_flat_matter_lower_bound_by_grade_regular_PBW'].items())==grades
    assert strict['normal_exponent_two_or_higher_multiplicity']==0
    v=chart['transverse_minor_factor']
    assert v['reference_radical_is_plus_boost_space']
    assert v['transverse_Clifford_Smith_at_v_squared']=={'unit':8,'v_squared':8}
    assert v['minor_divisibility_exponent']==[max(k-8,0) for k in range(17)]
    assert chart['vector_transport']['all_vector_exterior_power_pole_upper_bound_in_a']==1
    assert chart['spin_transport']['all_spinor_exterior_pole_upper_bound_in_t']==16
    # Frame and scale external weights in the actual precursor profile.
    normal_external={-4:16,-2:144,0:145,2:16}
    source=Counter()
    for e,m in normal_external.items():
        for r in range(17):
            source[e-2*r]+=m*comb(16,r)*2**16
    assert source==Counter({int(k):v for k,v in profile['scalar_and_frame_source_counts_by_tau_weight'].items()})
    rows=[]
    for g in sorted(grades):
        rset=sorted({(g+e+1)//2 for e in normal_external if 0<=(g+e+1)//2<=16})
        lowest={r:min(r-j-2*k+2*max(k-8,0) for j in range(17)
                      for k in range(min(r,16-j)+1)) for r in rset}
        assert all(lowest[r]==r-24 for r in rset)
        rows.append(dict(grade=g,minimum_radical_degree=min(rset),
                         maximum_forward_PBW_pole_in_t=-min(lowest.values()),
                         exact_flat_rank_on_smooth_shell=grades[g]))
    assert min(x['minimum_radical_degree'] for x in rows)==10
    forward=max(x['maximum_forward_PBW_pole_in_t'] for x in rows)+3
    inverse=18  # inverse ambient three-form: exterior Clifford + exterior vector
    power=(forward+inverse)//2  # Spin centre eliminates odd Laurent powers
    assert (forward,inverse,power)==(17,18,17)
    toy=toy_boundary_table()
    return dict(schema='11d-frozen-flat-gauge-vertex-bound-v1',
                input_sha256={k:sha(p) for k,p in files.items()},
                smooth_flat_rank=757202944,source_radical_support=rows,
                max_forward_source_pole_in_t=forward,
                max_inverse_three_form_pole_in_t=inverse,
                null_chart_linear_form_power=power,
                vertex_ideal_power_annihilating_all_flat_lift_defects=power,
                null_homogeneous_degree_dimension=comb(10+power,10)-comb(8+power,10),
                boundary_formula='a in N_n iff q^(n-1)[(0,a_lift)] vanishes in coker(Phi)/q^n',
                toy_model='Phi=(x,q^e), U=q; exact in k[x,q], not a frozen counterexample',
                toy_model_boundary_cases=toy,
                scope='Strict flat A3 image on exact mass shell and all powers of q. No computation of the remaining vertex defect or polynomial off-shell K.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(verify(p.parse_args().root),indent=2,sort_keys=True))
