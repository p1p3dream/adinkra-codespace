#!/usr/bin/env python3
"""Propagate certified missing highest weights through the streamed Cartan ranks."""
import argparse
from collections import Counter
from itertools import chain
import json
from math import factorial,prod
from pathlib import Path

from preflight_frozen_timelike_cartan_rank import mult
from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_gaussian_Cartan import exact_real_phase,gaussian_rank_native,real_rank_native
from seal_frozen_timelike_literal_cartan import highest_ranks
from verify_descendant_prolongation_certificate import sha


def orbit_size(w):
    sizes=Counter(map(abs,w))
    return factorial(5)//prod(factorial(v) for v in sizes.values())*2**(5-sizes[0] if sizes[0] else 4)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('plan','capacity','first_seal','out'):a.add_argument(k,type=Path)
    a.add_argument('--rank',type=Path,action='append',required=True)
    a.add_argument('--exact-gaussian',type=Path,action='append',default=[])
    a.add_argument('--flint',type=Path)
    z=a.parse_args()
    P,C,X=(json.loads(f.read_bytes()) for f in (z.plan,z.capacity,z.first_seal))
    assert P['conditioned_capacity_sha256']==sha(z.capacity)
    assert X['plan_sha256']==sha(z.plan)
    plan={tuple(q['doubled_weight']):q for q in P['blocks']}
    E={}
    L={}
    for b in X['blocks']:
        w=tuple(b['doubled_weight'])
        assert all(plan[w][k]==v for k,v in plan[w].items() if k in b)
        L[w]=max(b['joint_rank_by_prime'])
        if b['joint_rank_exact']:
            E[w]=b['conditioned_A3_rank_lower_bound']+b['exact_metric_rank']
            assert E[w]>=L[w]
    for f in z.rank:
        A=json.loads(f.read_bytes())
        assert A['plan_sha256']==sha(z.plan) and A['literal_plan_inputs']==X['literal_plan_inputs']
        assert A.get('scale_bank_uses_typed_metric_normalization')
        assert A['primes']==X['primes']
        for b in A['blocks']:
            w=tuple(b['doubled_weight']); q=plan[w]
            assert all(b[k]==v for k,v in q.items())
            assert b['joint_rank_by_prime']==[s['rank'] for s in b['GPU_joint']]
            assert all((s['rows'],s['columns'])==(q['rows'],q['columns']) for s in b['GPU_joint'])
            L[w]=max(L.get(w,0),*b['joint_rank_by_prime'])
    for f in z.exact_gaussian:
        A=json.loads(f.read_bytes())
        assert A['scale_bank_uses_typed_metric_normalization'] and A['input_plan_sha256']==X['literal_plan_inputs']['plan']
        assert z.flint and A['rank_library_sha256']==sha(z.flint)
        for q in A['blocks']:
            w=tuple(q['doubled_weight']); reference=plan[w]
            assert all(q[k]==reference[k] for k in ('rows','columns','metric_rows'))
            assert q['exact_metric_rank']==reference['exact_metric_rank']
            A0=q['D_times_joint_Gaussian_matrix']
            if 'row_realifying_i_exponents' in q:
                data=exact_real_phase(A0)
                assert data is not None
                B,rr,cc=data
                assert (rr,cc)==(q['row_realifying_i_exponents'],q['column_realifying_i_exponents'])
                r=real_rank_native(B,z.flint)
            else:
                r=gaussian_rank_native(A0,z.flint)
            assert r==q['exact_joint_rank'] and L[w]<=r<=reference['joint_rank_upper_bound']
            assert E.get(w,r)==r
            E[w]=r
    records=[]
    while True:
        hi=highest_ranks(plan,E)
        defects={tuple(s['highest_weight_doubled']):s['conditioned_A3_prior_upper_multiplicity']-s['conditioned_A3_multiplicity']
                 for s in hi if s['extra_exact_missing_A3_rank_from_this_sector']}
        caps={}
        for w,q in plan.items():
            allowed=q['joint_rank_upper_bound']-sum(c*mult(hw,w) for hw,c in defects.items())
            assert allowed>=max(L.get(w,0),E.get(w,0)) and allowed>=q['exact_metric_rank']
            caps[w]=allowed
        added={w:r for w,r in L.items() if w not in E and r==caps[w]}
        if not added:break
        E.update(added)
        records.append(len(added))
    lower_h=sum(q['conditioned_A3_actual_rank_contribution'] for q in hi)
    lower_l=sum(orbit_size(w)*(max(r,E.get(w,0))-plan[w]['exact_metric_rank']) for w,r in L.items())
    interval=[max(lower_h,lower_l),
              C['combined_ordinary_curvature_rank_upper_bound_on_simple_module']-3600190-
              sum(q['extra_exact_missing_A3_rank_from_this_sector'] for q in hi)]
    report={'schema':'11d-frozen-timelike-streamed-rank-interval-v1',
            'inputs':{f.name:sha(f) for f in chain((z.plan,z.capacity,z.first_seal),z.rank,z.exact_gaussian)},
            'covered_Cartan_weights':len(L),'exact_Cartan_weights':len(E),'total_Cartan_weights':len(plan),
            'rank_upper_bound_propagation_iteration_counts':records,
            'lower_bound_via_completed_highest_weight_sectors':lower_h,
            'lower_bound_via_Cartan_Weyl_orbit_aggregation':lower_l,
            'all_joint_ranks_exact':len(E)==len(plan) and interval[0]==interval[1],
            'exact_highest_weight_multiplicities':hi,'conditioned_A3_rank_interval_on_simple_module':interval,
            'joint_curvature_rank_interval_on_regular_PBW_module':[(r+3600190)*2**16 for r in interval],
            'weights':[{**q,'literal_rank_lower_bound':L.get(w,q['exact_metric_rank']),
                        'improved_rank_upper_bound':caps[w],'exact_joint_rank':E.get(w)}
                       for w,q in plan.items()]}
    publish(z.out,report)
    print(len(L),len(E),interval,records,flush=True)


if __name__=='__main__':
    main()
