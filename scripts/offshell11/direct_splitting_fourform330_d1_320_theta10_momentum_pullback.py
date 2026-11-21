#!/usr/bin/env python3
"""Pull degree-eleven momentum target covectors back to degree-ten highest seeds."""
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
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_complex(out,key,re,im):
    old=out.get(key,(0,0))
    new=(old[0]+re,old[1]+im)
    if any(new):out[key]=new
    else:out.pop(key,None)


def query(k,label,branch,j,target_label,wrong_pairing=False,degree=10,pair_path_override=None):
    pair_path=pair_path_override or BASE/f'theta11_pair_j{j}_{target_label}.json'
    target=json.loads(pair_path.read_text());w=json.loads(batch.W.read_text())
    if not target['passed'] or target.get('target_type',target_label)!=target_label or target.get('radical_degree',j)!=j:
        raise AssertionError('target sector')
    exterior_count=target.get('exterior_highest_copies',target.get('exterior_type128_highest_copies'))
    _,inverse=batch.probe.actions()
    pre=json.loads((BASE/'theta12_lift_preflight.json').read_text())
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    physical=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors'][target_label]['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*exterior_count+exterior_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for rho,(beta,psign) in paction.items():
                    if not (tmask>>rho&1):continue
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
    g,c,h=batch.scalar.frame();spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    inverse_spinor={}
    for factor in range(2):
        for abstract,(label,coefficient) in enumerate(spinor[factor]):
            if label in inverse_spinor:raise AssertionError('physical label duplicate')
            inverse_spinor[label]=(factor,abstract)
    result=defaultdict(lambda:defaultdict(dict))
    original_terms=0
    for mask,by_form in physical.items():
        radical=tuple(sorted(inverse_spinor[label][1] for label in range(32)
                             if mask>>label&1 and inverse_spinor[label][0]==0))
        active=tuple(sorted(inverse_spinor[label][1] for label in range(32)
                            if mask>>label&1 and inverse_spinor[label][0]==1))
        if len(radical)!=k or len(active)!=degree-k:continue
        check,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
        if check!=mask:raise AssertionError('abstract spinor inverse')
        for form,rows in by_form.items():
            for ext,er,ei in forms.get(form,()):
                for rowid,cr,ci in rows:
                    fr,fi=batch.multiply(phase_pair,(er,ei))
                    qr,qi=batch.multiply((fr,fi),(cr,ci))
                    add_complex(result[ext][radical,active],rowid,qr,qi)
                    original_terms+=1
    return result,original_terms,target,pair_path


def adjoint_root(key,root):
    radical,active=key
    out={}
    for factor,items in enumerate((radical,active)):
        for slot,old in enumerate(items):
            raised=spin.spin_raise(old,root)
            if raised is None:continue
            changed=items[:slot]+(raised,)+items[slot+1:]
            orientation=sign(changed)
            if not orientation:continue
            prior=(tuple(sorted(changed)),active) if factor==0 else (radical,tuple(sorted(changed)))
            value=out.get(prior,0)+orientation
            if value:out[prior]=value
            else:out.pop(prior,None)
    return out


def adjoint_word(key,path):
    out={key:1}
    for root in reversed(path):
        nxt={}
        for current,coefficient in out.items():
            for prior,orientation in adjoint_root(current,root).items():
                value=nxt.get(prior,0)+coefficient*orientation
                if value:nxt[prior]=value
                else:nxt.pop(prior,None)
        out=nxt
        if not out:break
    return out


def calculate(k,label,branch,j,target_label,copies,wrong_pairing=False,
              degree=10,pair_path_override=None):
    highest=BASE/f'theta{degree}_source_highest_fast_k{k}_{label}.json'
    if not highest.exists():
        highest=BASE/f'theta{degree}_source_highest_k{k}_{label}.json'
    data=json.loads(highest.read_text())
    if not data['passed'] or data['radical_degree']!=k or data['external_type']!=label:
        raise AssertionError('source highest')
    Q,original_terms,target,pair_path=query(k,label,branch,j,target_label,
                                             wrong_pairing=wrong_pairing,degree=degree,
                                             pair_path_override=pair_path_override)
    operators,dependent=extops.basis(label)
    if len(operators)!={'36':36,'84':84,'126':126}[label]:
        raise AssertionError('operator dimension')
    lookup=defaultdict(list)
    for local,copy in enumerate(copies):
        for radical,active,value in data['basis'][copy]:
            lookup[tuple(radical),tuple(active)].append((local,value))
    target_rows=target['paired_invariant_target_dimension']
    values=[[[Fraction(0),Fraction(0)] for _ in range(target_rows)] for _ in copies]
    adjoint_calls=0;nonzero_predecessors=0;highest_hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            for path,opfactor in operators[ext].items():
                predecessors=adjoint_word(key,path)
                adjoint_calls+=1;nonzero_predecessors+=len(predecessors)
                for prior,orientation in predecessors.items():
                    for local,source_coefficient in lookup.get(prior,()):
                        factor=opfactor*orientation*source_coefficient
                        for rowid,(qr,qi) in rows.items():
                            values[local][rowid][0]+=factor*qr
                            values[local][rowid][1]+=factor*qi
                            highest_hits+=1
    return values,{'original_query_terms':original_terms,
                   'distinct_abstract_query_keys':sum(map(len,Q.values())),
                   'adjoint_calls':adjoint_calls,
                   'nonzero_predecessors':nonzero_predecessors,
                   'highest_source_hits':highest_hits,'dependent_external_paths':dependent,
                   'target_rows':target_rows},highest,pair_path


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=tuple(range(6)))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('j',type=int,choices=tuple(range(6)))
    parser.add_argument('target_label',choices=('16','128'))
    parser.add_argument('--copies',type=int,nargs='+')
    parser.add_argument('--no-mutation',action='store_true')
    args=parser.parse_args()
    if args.label=='84':
        if args.branch not in ('84p','84n'):raise AssertionError('physical 84 branch')
    elif args.branch!=args.label:raise AssertionError('physical external branch')
    if args.k!=args.j:raise AssertionError('momentum preserves radical degree')
    highest=BASE/f'theta10_source_highest_fast_k{args.k}_{args.label}.json'
    if not highest.exists():
        highest=BASE/f'theta10_source_highest_k{args.k}_{args.label}.json'
    data=json.loads(highest.read_text())
    copies=args.copies if args.copies is not None else list(range(data['multiplicity']))
    values,counts,highest,pair_path=calculate(args.k,args.label,args.branch,args.j,
                                               args.target_label,copies)
    mutation=None
    if not args.no_mutation:
        wrong,_,_,_=calculate(args.k,args.label,args.branch,args.j,args.target_label,
                              copies,wrong_pairing=True)
        mutation=next(({'copy':copy,'row':i,
                        'correct':[[x.numerator,x.denominator] for x in values[local][i]],
                        'unpaired':[[x.numerator,x.denominator] for x in wrong[local][i]]}
                       for local,copy in enumerate(copies)
                       for i in range(len(values[local]))
                       if values[local][i]!=wrong[local][i]),None)
    stem=f'theta10_momentum_pullback_k{args.k}_{args.branch}_j{args.j}_{args.target_label}'
    out=BASE/f'{stem}.json'
    report={'schema':'direct-splitting-fourform330-theta10-momentum-pullback-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'physical_branch':args.branch,'target_radical_degree':args.j,
            'target_type':args.target_label,'copies':copies,
            'query_and_adjoint_counts':counts,
            'projected_momentum_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'unpaired_hodge_mutation_first_difference':mutation,
            'unpaired_hodge_mutation_tested':not args.no_mutation,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in
                (highest,pair_path,batch.W,batch.PHASE,batch.probe.ACTIONS)},
            'boundary':'Exact adjoint-lowering momentum columns on one complete invariant '
                       'theta-eleven target sector. Physical transport controls, all source '
                       'blocks and p0 symbol equations are required for a whole-source claim.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':copies,'counts':counts}),flush=True)


if __name__=='__main__':main()
