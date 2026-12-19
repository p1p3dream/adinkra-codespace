#!/usr/bin/env python3
"""Exact radical-zero L330 scalar coordinate on theta10 highest sources."""
import argparse
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
import direct_splitting_fourform330_d1_320_theta10_adjoint_sector as adj
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_jet_witness as jet

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta10_leading_scalar_target_j0.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def query(k,label,branch,wrong_pairing=False):
    target=json.loads(TARGET.read_text())
    if not target['passed'] or target['invariant_dimension']!=1:
        raise AssertionError('scalar target')
    g,c,h=batch.scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    physical=defaultdict(lambda:defaultdict(list))
    for form in itertools.combinations(range(11),4):
        matrix=jet.matrices(gamma,c,metric,form)[0]
        for rowid,tmask in enumerate([target['coordinate_mask']]):
            unused=[i for i in range(32) if not tmask>>i&1]
            for first,second in itertools.combinations(unused,2):
                coefficient=matrix[first,second]
                if not coefficient:continue
                smask=tmask|(1<<first)|(1<<second)
                pos1=(smask&((1<<first)-1)).bit_count()
                pos2=(smask&((1<<second)-1)).bit_count()
                derivative_sign=-1 if (pos1+pos2-1)&1 else 1
                cr,ci=batch.image.gaussian(derivative_sign*coefficient)
                if cr or ci:
                    physical[smask][batch.FORMS[form]].append((rowid,cr,ci))
    length={'36':2,'84':3,'126':4}[label]
    exts=list(itertools.combinations(range(9),length))
    ext_index={ext:i for i,ext in enumerate(exts)}
    forms=defaultdict(list)
    for ext in exts:
        paired,scale=batch.image.inverse_form_metric(ext)
        source_index=ext_index[ext if wrong_pairing else paired]
        for form,coefficient in batch.image.vector_transport(ext,branch).items():
            er,ei=batch.image.gaussian(scale*coefficient)
            forms[batch.FORMS[form]].append((source_index,er,ei))
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    inverse_spinor={}
    for factor in range(2):
        for abstract,(physical_label,coefficient) in enumerate(spinor[factor]):
            if physical_label in inverse_spinor:raise AssertionError('spinor label duplicate')
            inverse_spinor[physical_label]=(factor,abstract)
    result=defaultdict(lambda:defaultdict(dict));original_terms=0
    for mask,by_form in physical.items():
        radical=tuple(sorted(inverse_spinor[index][1] for index in range(32)
                             if mask>>index&1 and inverse_spinor[index][0]==0))
        active=tuple(sorted(inverse_spinor[index][1] for index in range(32)
                            if mask>>index&1 and inverse_spinor[index][0]==1))
        if len(radical)!=k or len(active)!=10-k:continue
        check,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
        if check!=mask:raise AssertionError('abstract spinor inverse')
        for form,rows in by_form.items():
            for ext,er,ei in forms.get(form,()):
                for rowid,cr,ci in rows:
                    fr,fi=batch.multiply(phase_pair,(er,ei))
                    qr,qi=batch.multiply((fr,fi),(cr,ci))
                    adj.add_complex(result[ext][radical,active],rowid,qr,qi)
                    original_terms+=1
    return result,original_terms


def calculate(k,label,branch,copies,wrong_pairing=False):
    highest=BASE/f'theta10_source_highest_fast_k{k}_{label}.json'
    if not highest.exists(): highest=BASE/f'theta10_source_highest_k{k}_{label}.json'
    source=json.loads(highest.read_text())
    if not source['passed'] or source['multiplicity']<max(copies,default=-1)+1:
        raise AssertionError('source highest')
    Q,original_terms=query(k,label,branch,wrong_pairing)
    operators,dependent=extops.basis(label)
    lookup=defaultdict(list)
    for local,copy in enumerate(copies):
        for radical,active,value in source['basis'][copy]:
            lookup[tuple(radical),tuple(active)].append((local,value))
    values=[[[Fraction(0),Fraction(0)] for _ in range(1)] for _ in copies]
    adjoint_calls=0;hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            for path,opfactor in operators[ext].items():
                predecessors=adj.adjoint_word(key,path)
                adjoint_calls+=1
                for prior,orientation in predecessors.items():
                    for local,coefficient in lookup.get(prior,()):
                        factor=opfactor*orientation*coefficient
                        for rowid,(qr,qi) in rows.items():
                            values[local][rowid][0]+=factor*qr
                            values[local][rowid][1]+=factor*qi
                            hits+=1
    return values,{'original_query_terms':original_terms,
                   'distinct_abstract_query_keys':sum(map(len,Q.values())),
                   'adjoint_calls':adjoint_calls,'highest_source_hits':hits,
                   'dependent_external_paths':dependent},highest


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(0,1,2))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('--copies',type=int,nargs='+')
    args=parser.parse_args()
    if args.label=='84':
        if args.branch not in ('84p','84n'):raise AssertionError('84 branch')
    elif args.branch!=args.label:raise AssertionError('external branch')
    source_path=BASE/f'theta10_source_highest_fast_k{args.k}_{args.label}.json'
    if not source_path.exists(): source_path=BASE/f'theta10_source_highest_k{args.k}_{args.label}.json'
    source=json.loads(source_path.read_text())
    copies=args.copies if args.copies is not None else list(range(source['multiplicity']))
    values,counts,highest=calculate(args.k,args.label,args.branch,copies)
    wrong,_,_=calculate(args.k,args.label,args.branch,copies,wrong_pairing=True)
    mutation=next(({'copy':copy,'coordinate':i,
                    'paired':[[x.numerator,x.denominator] for x in values[local][i]],
                    'unpaired':[[x.numerator,x.denominator] for x in wrong[local][i]]}
                   for local,copy in enumerate(copies) for i in range(1)
                   if values[local][i]!=wrong[local][i]),None)
    out=BASE/f'theta10_leading_scalar_j0_adjoint_k{args.k}_{args.branch}.json'
    report={'schema':'direct-splitting-fourform330-theta10-leading-scalar-j0-adjoint-sector-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'physical_branch':args.branch,'copies':copies,
            'scalar_coordinate_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'query_and_adjoint_counts':counts,
            'unpaired_hodge_mutation_first_difference':mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (highest,TARGET,batch.PHASE)},
            'boundary':'One exact radical-zero leading L330 scalar coordinate for one '
                       'theta10 highest-source branch. P320 symbol kernel and momentum '
                       'obstruction require additional maps and independent replay.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'counts':counts}),flush=True)


if __name__=='__main__':main()
