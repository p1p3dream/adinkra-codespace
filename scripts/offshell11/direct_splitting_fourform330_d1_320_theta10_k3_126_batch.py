#!/usr/bin/env python3
"""Exact batched k3/type126 correction columns on the j3/type128 target sector."""
import argparse
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta9_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta9_pair_j3_128 as pair
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST=BASE/'theta10_source_highest_k3_126.json'
PAIR=BASE/'theta9_pair_j3_128.json'
W=BASE/'theta9_w320_dual_pairing.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
FORMS={form:i for i,form in enumerate(itertools.combinations(range(11),4))}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def rank(columns):
    pivots={}
    for column in columns:
        row={i:Fraction(value) for i,value in enumerate(column) if value}
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                scale=row[lead]
                pivots[lead]={i:v/scale for i,v in row.items()}
                break
            scale=row[lead]
            row={i:row.get(i,0)-scale*old.get(i,0) for i in set(row)|set(old)}
            row={i:v for i,v in row.items() if v}
    return len(pivots)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--start',type=int,required=True)
    parser.add_argument('--count',type=int,default=4)
    args=parser.parse_args()
    data=json.loads(HIGHEST.read_text())
    target=json.loads(PAIR.read_text())
    w=json.loads(W.read_text())
    if not (data['passed'] and target['passed'] and w['passed']):
        raise AssertionError('input receipts')
    end=min(args.start+args.count,data['multiplicity'])
    if not 0<=args.start<end:raise AssertionError('empty batch')
    columns=[{'radical_degree':3,'copy':index,'seed':data['basis'][index]}
             for index in range(args.start,end)]
    summary,rows=lowering.transport('126',columns)
    stem=f'theta10_k3_126_batch_{args.start}_{end}_j3_128'
    payload=BASE/f'{stem}_transport.json.gz'
    encoded=json.dumps({'schema':'direct-splitting-fourform330-theta10-batch-transport-v1',
                        'start':args.start,'end':end,'rows':rows},separators=(',',':')).encode()
    with payload.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as zipped:
            zipped.write(encoded)
    _,inverse=probe.actions()
    query=defaultdict(lambda:defaultdict(list))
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
                        cr,ci=multiply((wr,wi),(ar,ai))
                        cr*=orientation;ci*=orientation
                        if cr or ci:query[smask][form].append((rowid,cr,ci))
    exts=list(itertools.combinations(range(9),4))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*126
    for ext in exts:
        paired,metric=image.inverse_form_metric(ext)
        source_index=ext_index[paired]
        if mapped_forms[source_index] is not None:raise AssertionError('paired collision')
        mapped_forms[source_index]=[(FORMS[form],*image.gaussian(metric*coefficient))
                                    for form,coefficient in image.vector_transport(ext,'126').items()]
    if any(x is None for x in mapped_forms):raise AssertionError('external coevaluation')
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    values=[[[Fraction(0),Fraction(0)] for _ in range(56)] for _ in columns]
    records=0;matched_masks=0;hits=0
    for ext_index,copyrows in enumerate(rows):
        if len(copyrows)!=len(columns):raise AssertionError('batch width')
        for local,source in enumerate(copyrows):
            for radical,active,num,den in source:
                mask,phase_pair=pair.mapped_mask(radical,active,spinor)
                records+=1
                qform=query.get(mask)
                if qform is None:continue
                matched_masks+=1
                for form,er,ei in mapped_forms[ext_index]:
                    for rowid,cr,ci in qform.get(form,()):
                        fr,fi=multiply(phase_pair,(er,ei))
                        vr,vi=multiply((fr,fi),(cr,ci))
                        values[local][rowid][0]+=Fraction(num*vr,den)
                        values[local][rowid][1]+=Fraction(num*vi,den)
                        hits+=1
    if records!=sum(summary['support_by_copy']):raise AssertionError('source support')
    encoded_values=[[[[x.numerator,x.denominator] for x in pair]
                     for pair in column] for column in values]
    real_columns=[[x for pair in column for x in pair] for column in values]
    defect=[Fraction(x) for pair in target['projected_momentum_values'] for x in pair]
    source_rank=rank(real_columns)
    augmented_rank=rank(real_columns+[defect])
    report={'schema':'direct-splitting-fourform330-theta10-k3-126-batch-j3-128-v1',
            'passed':True,'start':args.start,'end':end,'copies':list(range(args.start,end)),
            'transport_summary':summary,'transport_payload':str(payload.relative_to(ROOT)),
            'transport_payload_sha256':sha(payload),
            'projected_d0_values_rational_pairs':encoded_values,
            'source_rank_on_56_rows':source_rank,
            'defect_augmented_rank_on_56_rows':augmented_rank,
            'source_records_checked':records,'source_masks_reaching_target_query':matched_masks,
            'source_action_hits':hits,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (HIGHEST,PAIR,W,PHASE,probe.ACTIONS)},
            'boundary':'Exact finite batch of k3/type126 correction columns on the complete j3/type128 target sector. Rank augmentation by a partial batch does not exclude the full 444-channel correction space or decide momentum lift.'}
    out=BASE/f'{stem}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(columns),'source_rank':source_rank,
                      'augmented_rank':augmented_rank,'records':records,'hits':hits}),flush=True)


if __name__=='__main__':main()
