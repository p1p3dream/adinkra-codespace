#!/usr/bin/env python3
"""Bind both physical 84 branches of theta10 k3 adjoint and forward controls."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_combined_rank as exact

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    bindings={};ranks={};supports={}
    for branch in ('84p','84n'):
        sectors={};direct={}
        for typ in ('128','16'):
            p=BASE/f'theta10_adjoint_k3_{branch}_j3_{typ}.json'
            q=BASE/f'theta10_direct_k3_{branch}_copy0_j3_{typ}.json'
            sectors[typ]=json.loads(p.read_text())
            direct[typ]=json.loads(q.read_text())
            bindings[str(p.relative_to(ROOT))]=sha(p)
            bindings[str(q.relative_to(ROOT))]=sha(q)
            if sectors[typ]['copies']!=list(range(20)) or not sectors[typ]['passed']:
                raise AssertionError('adjoint source count')
            if not direct[typ]['passed'] or direct[typ]['copy']!=0:
                raise AssertionError('forward control')
            old=direct[typ]['projected_d0_values_rational_pairs']
            new=sectors[typ]['projected_d0_values_rational_pairs'][0]
            if old!=new:raise AssertionError('forward/adjoint coordinate mismatch')
        columns=[[Fraction(*value)
                  for typ in ('128','16')
                  for pair in sectors[typ]['projected_d0_values_rational_pairs'][copy]
                  for value in pair]
                 for copy in range(20)]
        ranks[branch]=exact.rank(columns)[0]
        supports[branch]={typ:sum(any(number[0] for number in pair)
                                  for copy in sectors[typ]['projected_d0_values_rational_pairs']
                                  for pair in copy)
                          for typ in ('128','16')}
    if supports['84n']['128']!=0 or ranks!={'84p':20,'84n':11}:
        raise AssertionError('84 branch rank pattern')
    source=BASE/'theta10_source_highest_k3_84.json'
    independent=BASE/'theta10_source_highest_k3_84_independent_audit.json'
    bindings[str(source.relative_to(ROOT))]=sha(source)
    bindings[str(independent.relative_to(ROOT))]=sha(independent)
    report={'schema':'direct-splitting-fourform330-theta10-k3-84-validation-v1',
            'passed':True,'source_multiplicity_per_physical_branch':20,
            'target_j3_singlet_dimension':100,'branch_source_ranks':ranks,
            'nonzero_complex_rows_by_branch_and_type':supports,
            'forward_copy0_matches_all_target_rows':True,
            'bindings':bindings,
            'boundary':'Two physical 84 branches on complete j3 target, with one direct '
                       'forward control per branch/type. Other source families, j4/j5 '
                       'targets and full theta10 lift remain open.'}
    out=BASE/'theta10_k3_84_validation.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'ranks':ranks,'support':supports}),flush=True)


if __name__=='__main__':main()
