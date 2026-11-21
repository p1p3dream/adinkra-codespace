#!/usr/bin/env python3
"""Pull j3/type128 theta10 target covectors back to abstract highest source seeds."""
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


def query(wrong_pairing=False):
    target=json.loads(batch.PAIR.read_text());w=json.loads(batch.W.read_text())
    _,inverse=batch.probe.actions()
    physical=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors']['128']['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*28+exterior_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for beta in range(32):
                    if tmask>>beta&1:continue
                    smask=tmask|(1<<beta)
                    orientation=-1 if (smask&((1<<beta)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        cr,ci=batch.multiply((wr,wi),(ar,ai))
                        cr*=orientation;ci*=orientation
                        if cr or ci:physical[smask][form].append((rowid,cr,ci))
    exts=list(itertools.combinations(range(9),4))
    ext_index={ext:i for i,ext in enumerate(exts)}
    forms=defaultdict(list)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        source_index=ext_index[ext if wrong_pairing else paired]
        for form,coefficient in batch.image.vector_transport(ext,'126').items():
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
        if len(radical)!=3 or len(active)!=7:continue
        check,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
        if check!=mask:raise AssertionError('abstract spinor inverse')
        for form,rows in by_form.items():
            for ext,er,ei in forms.get(form,()):
                for rowid,cr,ci in rows:
                    fr,fi=batch.multiply(phase_pair,(er,ei))
                    qr,qi=batch.multiply((fr,fi),(cr,ci))
                    add_complex(result[ext][radical,active],rowid,qr,qi)
                    original_terms+=1
    return result,original_terms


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


def calculate(copies,wrong_pairing=False):
    data=json.loads(batch.HIGHEST.read_text())
    Q,original_terms=query(wrong_pairing=wrong_pairing)
    operators,dependent=extops.basis('126')
    if len(operators)!=126:raise AssertionError('operator dimension')
    lookup=defaultdict(list)
    for local,copy in enumerate(copies):
        for radical,active,value in data['basis'][copy]:
            lookup[tuple(radical),tuple(active)].append((local,value))
    values=[[[Fraction(0),Fraction(0)] for _ in range(56)] for _ in copies]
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
                   'highest_source_hits':highest_hits,'dependent_external_paths':dependent}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('copies',type=int,nargs='+')
    args=parser.parse_args()
    values,counts=calculate(args.copies)
    wrong,_=calculate(args.copies[:1],wrong_pairing=True)
    mutation=next(({'row':i,'correct':[[x.numerator,x.denominator] for x in value],
                    'unpaired':[[x.numerator,x.denominator] for x in wrong[0][i]]}
                   for i,value in enumerate(values[0]) if value!=wrong[0][i]),None)
    if mutation is None:raise AssertionError('Hodge-unpaired mutation not detected')
    direct={}
    for copy in args.copies:
        p=BASE/('theta10_k3_126_batch_0_2_j3_128.json' if copy<2 else
                f'theta10_k3_126_batch_{copy}_{copy+1}_j3_128.json')
        if p.exists():
            data=json.loads(p.read_text())
            local=copy if copy<2 else 0
            old=[[Fraction(*x) for x in pair]
                 for pair in data['projected_d0_values_rational_pairs'][local]]
            actual=values[args.copies.index(copy)]
            if old!=actual:raise AssertionError(('adjoint/direct mismatch',copy,
                [(i,a,b) for i,(a,b) in enumerate(zip(old,actual)) if a!=b][:2]))
            direct[str(copy)]=sha(p)
    out=BASE/'theta10_adjoint_k3_126_j3_128_validation.json'
    report={'schema':'direct-splitting-fourform330-theta10-adjoint-j3-128-validation-v1',
            'passed':True,'copies':args.copies,'query_and_adjoint_counts':counts,
            'projected_d0_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'unpaired_hodge_mutation_first_difference':mutation,
            'direct_batch_receipt_sha256':direct,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in
                (batch.HIGHEST,batch.PAIR,batch.W,batch.PHASE,batch.probe.ACTIONS)},
            'boundary':'Adjoint lowering on the complete j3/type128 invariant target row basis. '
                       'Direct physical transport comparisons are required before using it for new source blocks.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':args.copies,'counts':counts}),flush=True)


if __name__=='__main__':main()
