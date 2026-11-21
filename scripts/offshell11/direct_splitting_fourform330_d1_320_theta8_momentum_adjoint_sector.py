#!/usr/bin/env python3
"""Exact theta8 highest-source momentum response on one theta9 target sector."""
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

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta10_lift_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def query(k,label,branch,target_label,wrong_pairing=False):
    pair_path=BASE/f'theta9_pair_j{k}_{target_label}_sector_v2.json'
    if not pair_path.exists() and (k,target_label)==(3,'128'):
        pair_path=BASE/'theta9_pair_j3_128.json'
    target=json.loads(pair_path.read_text())
    w=json.loads(batch.W.read_text())
    pre=json.loads(PRE.read_text())
    if not (target['passed'] and pre['passed']):raise AssertionError('target/preflight')
    exterior_count=target.get('exterior_highest_copies',
                              target.get('exterior_type128_highest_copies'))
    _,inverse=batch.probe.actions()
    paction={rho:(beta,sgn) for beta,rho,sgn in pre['momentum_term_active_spinor_entries']}
    physical=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors'][target_label]['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*exterior_count+exterior_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for rho,(beta,psign) in paction.items():
                    if not tmask>>rho&1:continue
                    smask=tmask^(1<<rho)
                    orientation=-1 if (smask&((1<<rho)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        cr,ci=batch.multiply((wr,wi),(ar,ai))
                        cr*=orientation*psign;ci*=orientation*psign
                        if cr or ci:physical[smask][form].append((rowid,cr,ci))
    length={'36':2,'84':3,'126':4}[label]
    exts=list(itertools.combinations(range(9),length))
    ext_index={ext:i for i,ext in enumerate(exts)}
    forms=defaultdict(list)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        source_index=ext_index[ext if wrong_pairing else paired]
        for form,coefficient in batch.image.vector_transport(ext,branch).items():
            er,ei=batch.image.gaussian(metric*coefficient)
            forms[batch.FORMS[form]].append((source_index,er,ei))
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=batch.scalar.frame()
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
        if len(radical)!=k or len(active)!=8-k:continue
        check,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
        if check!=mask:raise AssertionError('abstract spinor inverse')
        for form,rows in by_form.items():
            for ext,er,ei in forms.get(form,()):
                for rowid,cr,ci in rows:
                    fr,fi=batch.multiply(phase_pair,(er,ei))
                    qr,qi=batch.multiply((fr,fi),(cr,ci))
                    adj.add_complex(result[ext][radical,active],rowid,qr,qi)
                    original_terms+=1
    return result,original_terms,target,pair_path


def calculate(k,label,branch,target_label,copies,wrong_pairing=False):
    highest=BASE/f'theta8_highest_k{k}_{label}.json'
    source=json.loads(highest.read_text())
    if not source['passed'] or source['multiplicity']<max(copies,default=-1)+1:
        raise AssertionError('source highest')
    Q,original_terms,target,pair_path=query(k,label,branch,target_label,wrong_pairing)
    operators,dependent=extops.basis(label)
    lookup=defaultdict(list)
    for local,copy in enumerate(copies):
        for radical,active,value in source['basis'][copy]:
            lookup[tuple(radical),tuple(active)].append((local,value))
    target_rows=target['paired_invariant_target_dimension']
    values=[[[Fraction(0),Fraction(0)] for _ in range(target_rows)] for _ in copies]
    adjoint_calls=0;highest_hits=0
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
                            highest_hits+=1
    return values,{'original_query_terms':original_terms,
                   'distinct_abstract_query_keys':sum(map(len,Q.values())),
                   'adjoint_calls':adjoint_calls,'highest_source_hits':highest_hits,
                   'dependent_external_paths':dependent,
                   'target_rows':target_rows},highest,pair_path


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(3,4,5))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target_label',choices=('16','128'))
    parser.add_argument('--copies',type=int,nargs='+')
    args=parser.parse_args()
    if args.label=='84':
        if args.branch not in ('84p','84n'):raise AssertionError('84 branch')
    elif args.branch!=args.label:raise AssertionError('external branch')
    source_path=BASE/f'theta8_highest_k{args.k}_{args.label}.json'
    source=json.loads(source_path.read_text())
    copies=args.copies if args.copies is not None else list(range(source['multiplicity']))
    values,counts,highest,pair_path=calculate(args.k,args.label,args.branch,
                                               args.target_label,copies)
    wrong,_,_,_=calculate(args.k,args.label,args.branch,args.target_label,
                          copies,wrong_pairing=True)
    mutation=next(({'copy':copy,'row':i,
                    'paired':[[x.numerator,x.denominator] for x in values[local][i]],
                    'unpaired':[[x.numerator,x.denominator] for x in wrong[local][i]]}
                   for local,copy in enumerate(copies)
                   for i in range(len(values[local]))
                   if values[local][i]!=wrong[local][i]),None)
    out=BASE/f'theta8_momentum_adjoint_k{args.k}_{args.branch}_j{args.k}_{args.target_label}.json'
    report={'schema':'direct-splitting-fourform330-theta8-momentum-adjoint-sector-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'physical_branch':args.branch,'target_type':args.target_label,
            'copies':copies,'projected_momentum_values_rational_pairs':[
                [[[value.numerator,value.denominator] for value in pair]
                 for pair in column] for column in values],
            'query_and_adjoint_counts':counts,
            'unpaired_hodge_mutation_first_difference':mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (highest,pair_path,PRE,batch.W,batch.PHASE,
                                     batch.probe.ACTIONS)},
            'boundary':'Exact invariant-target momentum response on one theta8 highest '
                       'source sector. Complete theta8 scalar and p0-symbol kernel tests '
                       'require all source branches and an independent transport replay.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'counts':counts}),flush=True)


if __name__=='__main__':main()
