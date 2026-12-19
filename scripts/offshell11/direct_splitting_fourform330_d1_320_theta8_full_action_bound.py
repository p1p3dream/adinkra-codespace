#!/usr/bin/env python3
"""Exact i64 and emission preflight for a full theta-eight projected derivative."""
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta8_leading_28term_abstract_combine.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source=json.loads(SOURCE.read_text())
    if not source['passed']:raise AssertionError('source combine')
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                     [c@x@(-c) for x in gamma])
    max_action_count=0;max_action_abs=0;action_noninteger=0
    for form,by_beta in actions.items():
        for entries in by_beta:
            max_action_count=max(max_action_count,len(entries))
            for _,_,coefficient in entries:
                z=complex(coefficient)
                if z.real and z.imag:
                    raise AssertionError('mixed Gaussian action coefficient')
                max_action_abs=max(max_action_abs,
                                   int(abs(z.real)+abs(z.imag)))
                if z.real!=round(z.real) or z.imag!=round(z.imag):
                    action_noninteger+=1
    if action_noninteger or max_action_count!=11 or max_action_abs!=7:
        raise AssertionError('action ABI')
    forms={};max_form_abs=0;max_form_count=0;max_metric=0
    max_metric_form_l1=0;form_noninteger=0
    for key,item in source['groups'].items():
        label=item['external_type'];branch=key.split(':')[1]
        length={'36':2,'84':3,'126':4}[label]
        summary=[]
        for ext in itertools.combinations(range(9),length):
            _,metric=image.inverse_form_metric(ext)
            words=image.vector_transport(ext,branch)
            maximum=0
            for value in words.values():
                z=complex(value)
                if z.real and z.imag:
                    raise AssertionError('mixed Gaussian form coefficient')
                max_form_abs=max(max_form_abs,
                                 int(abs(z.real)+abs(z.imag)))
                if z.real!=round(z.real) or z.imag!=round(z.imag):
                    form_noninteger+=1
                maximum+=int(abs(z.real)+abs(z.imag))
            max_form_count=max(max_form_count,len(words))
            if int(metric)!=metric:
                raise AssertionError('noninteger external metric')
            max_metric=max(max_metric,abs(int(metric)))
            max_metric_form_l1=max(max_metric_form_l1,abs(int(metric))*maximum)
            summary.append({'metric':int(metric),'forms':len(words),
                            'form_l1':maximum})
        forms[key]={'external_dimension':len(summary),
                    'max_form_count':max(x['forms'] for x in summary),
                    'max_metric_form_l1':max(abs(x['metric'])*x['form_l1']
                                             for x in summary)}
    if form_noninteger or max_form_count!=16 or max_metric_form_l1!=64:
        raise AssertionError('form ABI')
    support=sum(item['aggregate_support'] for item in source['groups'].values())
    max_source=max(item['max_scaled_coefficient'] for item in source['groups'].values())
    if any(item['uniform_denominator']!=1 for item in source['groups'].values()):
        raise AssertionError('nonintegral source')
    source_theta_degree=8
    global_l1_bound=(support*max_source*max_metric_form_l1*
                     source_theta_degree*max_action_count*max_action_abs)
    max_emission_bound=support*max_form_count*source_theta_degree*max_action_count
    if global_l1_bound>=2**63:
        raise AssertionError('i64 global bound')
    out=BASE/'theta8_leading_28term_full_action_bound.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-full-action-bound-v1',
            'passed':True,'abstract_source_records':support,
            'max_source_integer_coefficient':max_source,
            'source_theta_degree':source_theta_degree,
            'projected_action_entries_per_form_beta':max_action_count,
            'max_projected_action_coefficient_abs':max_action_abs,
            'max_physical_form_terms_per_abstract_external':max_form_count,
            'max_metric_weighted_form_l1':max_metric_form_l1,
            'global_output_absolute_sum_bound':global_l1_bound,
            'worst_case_raw_emission_count_bound':max_emission_bound,
            'signed_i64_headroom_factor':(2**63-1)//global_l1_bound,
            'all_source_form_and_action_coefficients_integral':True,
            'by_group_form_bounds':forms,
            'bindings':{str(SOURCE.relative_to(ROOT)):sha(SOURCE)},
            'boundary':'Global l1 bound dominates every intermediate key '
                       'accumulator and every final key after all source '
                       'groups. It does not certify a GPU implementation, '
                       'hash-table capacity, or full P320 derivative result.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'global_l1_bound':global_l1_bound,
                      'emission_bound':max_emission_bound,
                      'headroom':report['signed_i64_headroom_factor']}))


if __name__=='__main__':main()
