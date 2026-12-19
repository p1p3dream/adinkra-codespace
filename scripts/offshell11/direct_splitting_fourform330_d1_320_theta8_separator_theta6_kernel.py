#!/usr/bin/env python3
"""Apply the theta-eight separator to the full 23D theta-six symbol kernel."""
import gzip
import argparse
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_separator_theta6_kernel.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask^=bit


def dual_source(separator,actions,momentum):
    reverse=defaultdict(list)
    for form,rows in actions.items():
        for beta,entries in enumerate(rows):
            for a,alpha,value in entries:
                reverse[a,alpha,beta].append((form,prior.gaussian(value)))
    by_rho=defaultdict(list)
    for beta in range(32):
        for rho in range(32):
            value=momentum[beta,rho]
            if value:by_rho[rho].append((beta,prior.gaussian(value)))
    q=defaultdict(lambda:[0,0])
    combinations=0
    for row,weight in zip(separator['rows'],separator['integer_functional']):
        a,alpha,target,component=row
        for rho in bits(target):
            source=target^(1<<rho)
            orientation=-1 if (source&((1<<rho)-1)).bit_count()&1 else 1
            for beta,pair in by_rho[rho]:
                p=complex(*pair)
                for form,coefficient in reverse[a,alpha,beta]:
                    fr,fi=prior.gaussian(p*complex(*coefficient)*orientation)
                    entry=q[form,source]
                    if component==0:
                        entry[0]+=weight*fr
                        entry[1]-=weight*fi
                    else:
                        entry[0]+=weight*fi
                        entry[1]+=weight*fr
                    combinations+=1
    return {key:tuple(value) for key,value in q.items() if any(value)},combinations


def source_response(rows,exts,transformed,spinor,q,needed,denominator):
    index={ext:i for i,ext in enumerate(exts)}
    response=0;hits=0
    for ext in exts:
        paired,metric=prior.inverse_form_metric(ext)
        records=rows[index[paired]]
        external=transformed[ext]
        for radical,active,num,den in records:
            if den<=0 or denominator%den:raise AssertionError('source denominator')
            mapped=[spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels=[i for i,_ in mapped]
            orientation=prior.sign(labels)
            if not orientation:raise AssertionError('spinor collision')
            mask=sum(1<<i for i in labels)
            if mask not in needed:continue
            z=complex(metric*num*orientation)
            for _,value in mapped:z*=complex(*value)
            zr,zi=prior.gaussian(z)
            factor=denominator//den
            for form,value in external.items():
                pair=q.get((form,mask))
                if pair is None:continue
                vr,vi=prior.gaussian(value)
                re=zr*vr-zi*vi
                im=zr*vi+zi*vr
                response+=factor*(pair[0]*re+pair[1]*im)
                hits+=1
    if response%denominator:
        raise AssertionError(('nonintegral separator response',response,denominator))
    return response//denominator,hits


def independent_two_coordinate_relation(values,scalars):
    nonzero=[i for i,pair in enumerate(scalars) if pair!=(0,0)]
    for i,j in itertools.combinations(nonzero,2):
        a,b=scalars[i];c,d=scalars[j]
        determinant=a*d-b*c
        if determinant:
            x=Fraction(values[i]*d-values[j]*b,determinant)
            y=Fraction(a*values[j]-c*values[i],determinant)
            return {'pivot_indices':[i,j],'coefficients':[[x.numerator,x.denominator],
                                                           [y.numerator,y.denominator]],
                    'agrees_on_all_23':all(x*u+y*v==w
                                           for (u,v),w in zip(scalars,values))}
    return {'pivot_indices':[],'coefficients':None,'agrees_on_all_23':False}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--second',action='store_true')
    args=parser.parse_args()
    sep_path=BASE/('theta8_two_scalar_separators.json' if args.second
                   else 'theta8_exact_separator.json')
    enclosing=json.loads(sep_path.read_text())
    if not enclosing['passed']:raise AssertionError('separator unpassed')
    separator=(enclosing['second_separator'] if args.second else enclosing)
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    lowered=json.loads(lowering.OUT.read_text())
    kernel_path=BASE/'theta6_selected_kernel.json'
    kernel=json.loads(kernel_path.read_text())
    scalar_path=BASE/'theta6_l_two_coordinate.json'
    scalar_two=json.loads(scalar_path.read_text())
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=prior.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                    [c@x@(-c) for x in gamma])
    q,combinations=dual_source(separator,actions,c@g[1])
    needed={mask for form,mask in q}
    denominator=1
    for rows in payload.values():
        for external in rows:
            for copy in external:
                for _,_,_,den in copy:
                    denominator=math.lcm(denominator,den)
    if denominator>128:raise AssertionError('unexpected denominator')
    values=[];labels=[];hits=[]
    for branch in prior.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        exts=list(itertools.combinations(range(9),lowering.transport.LENGTHS[label]))
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        for j,(degree,copy) in enumerate(lowered['modules'][label]['copy_labels']):
            rows=[external[j] for external in payload[label]]
            value,hit=source_response(rows,exts,transformed,spinor,q,needed,denominator)
            values.append(value);labels.append([branch,degree,copy]);hits.append(hit)
            if len(values)%10==0:
                print(json.dumps({'processed':len(values),'last_response':value,
                                  'last_hits':hit}),flush=True)
    if len(values)!=105:raise AssertionError('theta6 columns')
    basis_values=[sum(value*coefficient for value,coefficient in zip(values,vector))
                  for vector in kernel['basis']]
    fixed_index=14 if args.second else 13
    expected=(enclosing['second_residual14_response'] if args.second
              else enclosing['residual_response'])
    if basis_values[fixed_index]!=expected:
        raise AssertionError(('fixed witness mismatch',basis_values[fixed_index],
                              expected))
    if args.second and basis_values[13]:
        raise AssertionError('second separator did not kill first residual')
    scalars=[]
    for pair in scalar_two['selected_kernel_L_residuals']:
        first,second=pair
        if first[1]!=[0,1] or second[1]!=[0,1]:
            raise AssertionError('imaginary scalar coordinate')
        scalars.append((Fraction(*first[0]),Fraction(*second[0])))
    relation=independent_two_coordinate_relation(basis_values,scalars)
    report={'schema':'direct-splitting-fourform330-320-theta8-separator-theta6-kernel-v1',
            'passed':True,'theta6_column_count':len(values),
            'separator_kind':'second' if args.second else 'first',
            'selected_symbol_kernel_dimension':len(basis_values),
            'dual_source_support':len(q),'dual_source_terms':combinations,
            'needed_theta6_masks':len(needed),'common_abstract_denominator':denominator,
            'column_labels':labels,'column_separator_responses':values,
            'column_hit_counts':hits,'kernel_separator_responses':basis_values,
            'kernel_scalar_coordinates':[[[x.numerator,x.denominator],
                                          [y.numerator,y.denominator]]
                                         for x,y in scalars],
            'two_scalar_coordinate_relation':relation,
            'fixed_witness_index':fixed_index,
            'fixed_witness_response':basis_values[fixed_index],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (sep_path,lowering.OUT,lowering.PAYLOAD,
                                     kernel_path,scalar_path)},
            'boundary':'Exact pullback of ONE theta-eight separator through null momentum onto all23 selected-row theta-six symbol-kernel vectors. The selected kernel contains the full zero-momentum symbol kernel but may be larger. If the response is a nonzero scalar-coordinate functional, it gives only one necessary condition; a second scalar direction and full constraints remain open. No generic-null or physical quotient claim.'}
    out=BASE/('theta8_second_separator_theta6_kernel.json' if args.second
              else 'theta8_separator_theta6_kernel.json')
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'dual_source_support':len(q),
                      'relation':relation,
                      'nonzero_kernel_responses':sum(bool(x) for x in basis_values)}),flush=True)


if __name__=='__main__':main()
