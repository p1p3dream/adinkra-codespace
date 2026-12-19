#!/usr/bin/env python3
"""Sparse exact necessary theta-eight image on sampled theta-seven residual rows."""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL=BASE/'theta7_residual_sparse.json.gz'
STRIDE=64


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def screen_rows():
    with gzip.open(RESIDUAL,'rt') as handle:rows=json.load(handle)['rows']
    selected=[row for i,row in enumerate(rows) if i%STRIDE==0]
    keys={(a,alpha,mask) for a,alpha,mask,_,_ in selected}
    masks={mask for _,_,mask in keys}
    if len(keys)!=len(selected):raise AssertionError('duplicate selected row')
    return selected,keys,masks


def image(source,actions,keys,masks):
    out=defaultdict(complex)
    for (form,mask),value in source.items():
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            target=mask^bit
            if target not in masks:continue
            parity=-1 if (mask&(bit-1)).bit_count()&1 else 1
            for a,alpha,coefficient in actions[form][beta]:
                key=(a,alpha,target)
                if key in keys:out[key]+=value*parity*coefficient
    return {key:prior.gaussian(value) for key,value in out.items() if value}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4,5))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('start',type=int)
    parser.add_argument('end',type=int)
    args=parser.parse_args()
    stem=f'theta8_transport_k{args.k}_{args.label}_{args.start}_{args.end}'
    transport_receipt=BASE/f'{stem}.json'
    transport=json.loads(transport_receipt.read_text())
    if not transport['passed']:raise AssertionError('unpassed transport')
    payload_path=ROOT/transport['payload']
    if sha(payload_path)!=transport['payload_sha256']:raise AssertionError('transport hash')
    selected,keys,masks=screen_rows()
    structural_path=BASE/'theta8_structural_support.json'
    structural=json.loads(structural_path.read_text())
    if (structural['passed'] and structural['residual_sha256']==sha(RESIDUAL)
            and structural['possible_residual_coordinates'][str(args.k)][args.label]==0):
        branches=('84p','84n') if args.label=='84' else (args.label,)
        records=[{'branch':branch,'k':args.k,'copy':copy,'rows':[]}
                 for branch in branches for copy in transport['copies']]
        stats=[{'branch':branch,'copy':copy,'source_support':None,
                'selected_support':0,'max_coefficient':0,'structural_zero':True}
               for branch in branches for copy in transport['copies']]
        out=BASE/f'theta8_selected_k{args.k}_{args.label}_{args.start}_{args.end}.json.gz'
        report_path=out.with_suffix('').with_suffix('.json')
        encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta8-selected-payload-v1',
                            'columns':records},separators=(',',':')).encode()
        with out.open('wb') as raw:
            with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
                gz.write(encoded)
        report={'schema':'direct-splitting-fourform330-320-theta8-selected-image-v1',
                'passed':True,'k':args.k,'label':args.label,
                'copies':transport['copies'],'branches':list(branches),
                'selected_rows':len(selected),'selection_stride':STRIDE,
                'stats':stats,'transport_sha256':sha(transport_receipt),
                'structural_sha256':sha(structural_path),
                'residual_payload_sha256':sha(RESIDUAL),
                'payload':str(out.relative_to(ROOT)),'payload_sha256':sha(out),
                'boundary':'Exact zero on residual-supported rows follows from external-form and projected-action support, without physical source expansion. This says nothing about off-support spill in a full lift.'}
        report_path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
        print(json.dumps({'receipt':str(report_path.relative_to(ROOT)),
                          'sha256':sha(report_path),'structural_zero_columns':len(records)}),flush=True)
        return
    with gzip.open(payload_path,'rt') as handle:payload=json.load(handle)['rows']
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();t=cd.charge_dual();spinor=prior.spinor_maps(g,c,phase,t)
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=sextic.projected_actions(gamma,c,metric,dual_gamma)
    for rows in actions.values():
        for entries in rows:
            for _,_,coefficient in entries:prior.gaussian(coefficient)
    max_action_coefficient=max(abs(coefficient) for rows in actions.values()
                               for entries in rows for _,_,coefficient in entries)
    max_action_entries=max(len(entries) for rows in actions.values()
                           for entries in rows)
    branches=('84p','84n') if args.label=='84' else (args.label,)
    records=[];stats=[]
    for branch in branches:
        length=lowering.LENGTHS[args.label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        max_metric=max(abs(prior.inverse_form_metric(ext)[1]) for ext in exts)
        max_form_terms=max(len(row) for row in transformed.values())
        max_form_coefficient=max(abs(value) for row in transformed.values()
                                 for value in row.values())
        for j,copy in enumerate(transport['copies']):
            abstract=[item for row in payload for item in row[j]]
            if any(item[3]<=0 or item[3]&(item[3]-1) for item in abstract):
                raise AssertionError('non-dyadic abstract denominator')
            max_numerator=max(abs(item[2]) for item in abstract)
            max_denominator=max(item[3] for item in abstract)
            source_term_bound=(max_numerator*max_metric*
                               math.ceil(max_form_coefficient))
            source_bound=(len(abstract)*max_form_terms*source_term_bound)
            output_term_bound=source_bound*math.ceil(max_action_coefficient)
            output_bound=(output_term_bound*8*
                          max_action_entries)
            if source_bound>=2**(52-(max_denominator.bit_length()-1)):
                raise AssertionError(('source floating exactness bound',source_bound))
            if output_bound>=2**53:
                raise AssertionError(('output floating exactness bound',output_bound))
            source=prior.source_column([row[j] for row in payload],exts,transformed,spinor)
            if any(max(abs(x) for x in prior.gaussian(value))>=2**53 for value in source.values()):
                raise AssertionError('source coefficient exceeds exact float integer range')
            column=image(source,actions,keys,masks)
            records.append({'branch':branch,'k':args.k,'copy':copy,
                            'rows':[[a,alpha,mask,*pair]
                                    for (a,alpha,mask),pair in sorted(column.items())]})
            stats.append({'branch':branch,'copy':copy,'source_support':len(source),
                          'selected_support':len(column),
                          'max_abstract_denominator':max_denominator,
                          'source_term_absolute_bound':source_term_bound,
                          'dyadic_source_absolute_bound':source_bound,
                          'output_term_absolute_bound':output_term_bound,
                          'integer_output_absolute_bound':output_bound,
                          'max_coefficient':max((max(abs(x) for x in pair)
                                                 for pair in column.values()),default=0)})
            print(json.dumps({'branch':branch,'k':args.k,'copy':copy,
                              'source':len(source),'selected':len(column)}),flush=True)
    out=BASE/f'theta8_selected_k{args.k}_{args.label}_{args.start}_{args.end}.json.gz'
    report_path=out.with_suffix('').with_suffix('.json')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta8-selected-payload-v1',
                        'columns':records},separators=(',',':')).encode()
    with out.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta8-selected-image-v1',
            'passed':True,'k':args.k,'label':args.label,
            'copies':transport['copies'],'branches':list(branches),
            'selected_rows':len(selected),'selection_stride':STRIDE,
            'stats':stats,'transport_sha256':sha(transport_receipt),
            'residual_payload_sha256':sha(RESIDUAL),
            'payload':str(out.relative_to(ROOT)),'payload_sha256':sha(out),
            'boundary':'Necessary selected-row image only. A nonzero residual quotient excludes the theta-eight lift; membership here is not a full lift or source constraint.'}
    report_path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(report_path.relative_to(ROOT)),
                      'sha256':sha(report_path),'payload_sha256':sha(out),
                      'columns':len(records)}),flush=True)


if __name__=='__main__':main()
