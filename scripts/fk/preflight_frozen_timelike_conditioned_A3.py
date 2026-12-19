#!/usr/bin/env python3
"""Exact little-group capacity for the remaining strict metric-conditioned A3 rank."""
import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha
from verify_frozen_timelike_metric_rank import RHO,dominant,fock_irreps,irrep_dimension,plus


def twist(F,W):
    neg=tuple(-v for v in RHO)
    ans=Counter()
    for u,k in F.items():
        for x,z in W.items():
            v,s=dominant(plus(plus(u,RHO),x))
            if s:
                ans[plus(v,neg)]+=k*z*s
    assert all(v>=0 for v in ans.values())
    ans=+ans
    assert dimension(ans)==dimension(F)*sum(W.values())
    return ans


def dimension(F):
    return sum(n*irrep_dimension(w) for w,n in F.items())


def subtract(A,B):
    out=Counter(A)
    out.subtract(B)
    assert all(v>=0 for v in out.values())
    return +out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    d=a.results/'physical-dual-typed-first-local-gauge-20261119'
    r=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'metric_rank':d/'frozen-timelike-metric-Casimir-rank.json',
           'A3_plan_header':r/'strict-A3-formal-plan.json',
           'A3_plan':r/'strict-A3-formal-plan.bin',
           'gauge':d/'frozen-strict-missing-gauge-module.json'}
    m=json.loads(files['metric_rank'].read_bytes())
    a3=json.loads(files['A3_plan_header'].read_bytes())
    assert a3['plan_sha256']==sha(files['A3_plan'])
    assert m['cokernel_highest_weight_orthonormal_coordinates']==[6,0,0,0,0]
    assert m['cokernel_dimension_on_simple_Clifford_module']==4290
    v=[tuple(2*s*int(i==j) for i in range(5)) for j in range(5) for s in (-1,1)]
    V=Counter(v)
    H=Counter(plus(u,s) for u in v for s in product((-1,1),repeat=5))
    Met=Counter(plus(x,y) for x,y in combinations_with_replacement(v,2))
    Matter=Counter(plus(x,y) for x,y in combinations(v,2))
    Matter.update(plus(plus(x,y),z) for x,y,z in combinations(v,3))
    assert (sum(H.values()),sum(Met.values()),sum(Matter.values()))==(320,55,165)
    out=[]
    for chir in (-1,1):
        F=[fock_irreps(chir,i) for i in (0,1)]
        sectors=[]
        for i in (0,1):
            # H is odd and its A3 symbols are odd; Psi and its symbols are
            # even. The cancelled scalar Fock term is the temporal vector gauge.
            source_mod_gauge=subtract(twist(F[1-i],H),twist(F[i],V))
            assert dimension(source_mod_gauge)==310*2**15
            metric=twist(F[i],Met)
            if i==0:
                metric=subtract(metric,{(12,0,0,0,0):1})
            fixed_metric=subtract(source_mod_gauge,metric)
            matter=twist(F[i],Matter)
            rows=[]
            for w in sorted(matter):
                r=irrep_dimension(w)
                rows.append({'highest_weight_doubled':w,'irrep_dimension':r,
                             'conditioned_source_multiplicity':fixed_metric[w],
                             'A3_target_multiplicity':matter[w],
                             'A3_image_upper_multiplicity':min(matter[w],fixed_metric[w])})
            un=sum((q['A3_target_multiplicity']-q['A3_image_upper_multiplicity'])*q['irrep_dimension'] for q in rows)
            sectors.append({'output_Fock_parity':i,'source_dimension_mod_vector_gauge':dimension(source_mod_gauge),
                         'exact_metric_rank':dimension(metric),'metric_kernel_mod_vector_gauge':dimension(fixed_metric),
                         'A3_target_dimension':dimension(matter),'A3_cokernel_lower_bound':un,
                         'A3_conditioned_image_upper_bound':dimension(matter)-un,'matter_sectors':rows})
        out.append({'chirality':chir,'parities':sectors})
    upper=[sum(q['A3_conditioned_image_upper_bound'] for q in c['parities']) for c in out]
    assert upper[0]==upper[1]
    combined=upper[0]+m['exact_ordinary_metric_curvature_rank_on_simple_Clifford_module']
    invisible=(310*2**16-combined)*2**16
    o={'schema':'11d-frozen-timelike-metric-conditioned-A3-capacity-v1',
       'inputs':{k:sha(v) for k,v in files.items()},'chiralities':out,
       'combined_ordinary_curvature_rank_upper_bound_on_simple_module':combined,
       'combined_ordinary_curvature_rank_upper_bound_on_regular_PBW_module':combined*2**16,
       'curvature_kernel_mod_vector_gauge_lower_bound_on_regular_PBW_module':invisible,
       'scope':'Exact source and target multiplicities after removing known vector gauge and exact metric image; a capacity upper bound, not the literal conditioned A3 rank.'}
    publish(a.output,o)
    print(upper[0],combined,[(b['output_Fock_parity'],b['A3_cokernel_lower_bound'],len(b['matter_sectors'])) for b in out[0]['parities']])


if __name__=='__main__':
    main()
