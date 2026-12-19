#!/usr/bin/env python3
"""Seal the exact timelike ordinary image and source/target quotient characters."""
import argparse
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
import json
from pathlib import Path

from preflight_frozen_timelike_cartan_rank import neg,signed_orbit
from preflight_frozen_timelike_conditioned_A3 import dimension,subtract,twist
from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_literal_cartan import chamber
from seal_frozen_timelike_streamed_rank import orbit_size
from verify_descendant_prolongation_certificate import sha
from verify_frozen_timelike_metric_rank import RHO,fock_irreps,irrep_dimension,plus


def image_character(weight_ranks):
    out=Counter()
    orbit=signed_orbit(RHO)
    for w in weight_ranks:
        s=sum(c*weight_ranks.get(chamber(plus(plus(w,RHO),neg(v))),0) for v,c in orbit.items())
        assert s>=0,(w,s)
        if s:out[w]=s
    assert dimension(out)==sum(orbit_size(w)*r for w,r in weight_ranks.items())
    return out


def tables():
    V=[tuple(2*s*int(i==j) for i in range(5)) for j in range(5) for s in (-1,1)]
    H=Counter(plus(v,s) for v in V for s in product((-1,1),repeat=5))
    Sym=Counter(plus(x,y) for x,y in combinations_with_replacement(V,2))
    Three=Counter(plus(plus(x,y),z) for x,y,z in combinations(V,3))
    assert (sum(H.values()),sum(Sym.values()),sum(Three.values()))==(320,55,120)
    return Counter(V),H,Sym+Three


def encode(A):
    return [{'doubled_highest_weight':w,'multiplicity':n,'irrep_dimension':irrep_dimension(w)}
            for w,n in sorted(A.items())]


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('rank_seal','metric','gauge','output'):
        a.add_argument(k,type=Path)
    z=a.parse_args()
    W,M,K=(json.loads(f.read_bytes()) for f in (z.rank_seal,z.metric,z.gauge))
    assert W['all_joint_ranks_exact']
    assert W['exact_Cartan_weights']==W['covered_Cartan_weights']==W['total_Cartan_weights']==135
    r={tuple(w['doubled_weight']):w['exact_joint_rank'] for w in W['weights']}
    assert all(x is not None for x in r.values())
    im=image_character(r)
    d=2**16
    joint=dimension(im)
    lo,hi=W['joint_curvature_rank_interval_on_regular_PBW_module']
    assert joint*d==lo==hi
    metric=M['exact_ordinary_metric_curvature_rank_on_simple_Clifford_module']
    alo,ahi=W['conditioned_A3_rank_interval_on_simple_module']
    assert joint-metric==alo==ahi
    V,H,B=tables()
    F=[fock_irreps(1,i) for i in (0,1)]
    info=[]
    for i in (0,1):
        I=Counter({w:n for w,n in im.items() if w[0]%2==i})
        S=subtract(twist(F[1-i],H),twist(F[i],V))
        T=twist(F[i],B)+twist(F[1-i],H)
        invisible=subtract(S,I)
        missing=subtract(T,I)
        assert dimension(S)==310*d//2 and dimension(T)==495*d//2
        assert dimension(invisible)+dimension(I)==dimension(S)
        assert dimension(missing)+dimension(I)==dimension(T)
        info.append({'output_Fock_parity':i,'image_dimension':dimension(I),
                     'source_curvature_invisible_mod_ordinary_vector_gauge_dimension':dimension(invisible),
                     'ordinary_component_target_quotient_cokernel_dimension':dimension(missing),
                     'joint_image':encode(I),'source_curvature_invisible_mod_ordinary_vector_gauge':encode(invisible),
                     'ordinary_component_target_quotient_cokernel':encode(missing)})
    out={'schema':'11d-frozen-timelike-complete-ordinary-image-quotient-characters-v1',
         'inputs':{f.name:sha(f) for f in (z.rank_seal,z.metric,z.gauge)},
         'one_minimal_Clifford_module_dimension':d,
         'exact_metric_conditioned_A3_rank_on_minimal_module':alo,
         'exact_joint_ordinary_curvature_rank_on_minimal_module':joint,
         'exact_joint_ordinary_curvature_rank_on_regular_PBW_module':joint*d,
         'ordinary_curvature_cokernel_dimension_on_minimal_module':495*d-joint,
         'ordinary_curvature_cokernel_dimension_on_regular_PBW_module':(495*d-joint)*d,
         'ordinary_source_curvature_invisible_mod_ordinary_vector_gauge_dimension_on_minimal_module':310*d-joint,
         'ordinary_source_curvature_invisible_mod_ordinary_vector_gauge_dimension_on_regular_PBW_module':(310*d-joint)*d,
         'blocks':info,
         'scope':'Split timelike chart of the frozen strict extraction. Ordinary target component curvatures modulo their own conventional gauges are not the missing polynomial source gauge module. No mass-shell or off-shell construction claim.'}
    publish(z.output,out)
    print(joint,joint*d,(310*d-joint)*d,(495*d-joint)*d,flush=True)


if __name__=='__main__':
    main()
