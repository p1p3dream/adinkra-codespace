#!/usr/bin/env python3
"""Conservative dyadic floating exactness bounds for all loaded theta-eight batches."""
import gzip
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_numeric_bounds.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    g,c,h=scalar.frame();gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                    [c@x@(-c) for x in gamma])
    checked_action_coefficients=0
    for rows in actions.values():
        for entries in rows:
            for _,_,value in entries:
                prior.gaussian(value)
                checked_action_coefficients+=1
    max_action_coefficient=math.ceil(max(abs(value) for rows in actions.values()
                                         for entries in rows for _,_,value in entries))
    max_action_entries=max(len(entries) for rows in actions.values()
                           for entries in rows)
    geometry={}
    for branch in ('36','84p','84n','126'):
        label='84' if branch.startswith('84') else branch
        exts=list(itertools.combinations(range(9),lowering.LENGTHS[label]))
        transformed=[prior.vector_transport(ext,branch) for ext in exts]
        geometry[branch]=(max(abs(prior.inverse_form_metric(ext)[1]) for ext in exts),
                          max(map(len,transformed)),
                          math.ceil(max(abs(value) for row in transformed
                                        for value in row.values())))
    rows=[];bindings={}
    for path in sorted(BASE.glob('theta8_selected_k*_*.json')):
        receipt=json.loads(path.read_text())
        if receipt.get('schema')!='direct-splitting-fourform330-320-theta8-selected-image-v1':
            continue
        transport_path=BASE/path.name.replace('theta8_selected_','theta8_transport_',1)
        transport=json.loads(transport_path.read_text())
        if transport.get('skipped_by_structural_support'):continue
        payload=ROOT/transport['payload']
        if sha(payload)!=transport['payload_sha256']:raise AssertionError('transport payload')
        with gzip.open(payload,'rt') as handle:data=json.load(handle)['rows']
        bindings[str(path.relative_to(ROOT))]=sha(path)
        bindings[str(transport_path.relative_to(ROOT))]=sha(transport_path)
        for j,copy in enumerate(transport['copies']):
            count=0;maximum=0;denominator=1
            for ext in data:
                for radical,active,num,den in ext[j]:
                    if den<=0 or den&(den-1):
                        raise AssertionError('non-dyadic denominator')
                    count+=1;maximum=max(maximum,abs(num));denominator=max(denominator,den)
            for branch in receipt['branches']:
                metric,forms,coefficient=geometry[branch]
                source_term=maximum*metric*coefficient
                source_accumulator=count*forms*source_term
                output_term=source_accumulator*max_action_coefficient
                output_accumulator=output_term*8*max_action_entries
                source_limit=2**(52-(denominator.bit_length()-1))
                okay=source_accumulator<source_limit and output_accumulator<2**53
                if not okay:raise AssertionError(('floating exactness bound',branch,copy,
                                                   source_accumulator,output_accumulator))
                rows.append({'k':receipt['k'],'branch':branch,'copy':copy,
                             'abstract_records':count,'max_abstract_numerator':maximum,
                             'max_abstract_denominator':denominator,
                             'source_term_bound':source_term,
                             'source_accumulator_bound':source_accumulator,
                             'source_limit':source_limit,
                             'output_term_bound':output_term,
                             'output_accumulator_bound':output_accumulator,
                             'output_limit':2**53})
    report={'schema':'direct-splitting-fourform330-320-theta8-numeric-bounds-v1',
            'passed':True,'bounded_physical_channels':len(rows),
            'max_source_bound':max((x['source_accumulator_bound'] for x in rows),default=0),
            'max_output_bound':max((x['output_accumulator_bound'] for x in rows),default=0),
            'max_action_coefficient':max_action_coefficient,
            'checked_gaussian_integer_projected_action_coefficients':checked_action_coefficients,
            'max_action_entries_per_source_spinor':max_action_entries,
            'columns':rows,'bindings':bindings,
            'boundary':'Conservative per-term and per-accumulator magnitude bounds for dyadic complex arithmetic in already loaded physical-image batches. Exact integer/rational replay of a final obstruction witness remains a separate independent audit.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'channels':len(rows),'max_source_bound':report['max_source_bound'],
                      'max_output_bound':report['max_output_bound']}))


if __name__=='__main__':main()
