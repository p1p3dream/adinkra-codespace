#!/usr/bin/env python3
"""Forward-transport control for one theta12 source and theta11 target sector."""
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
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adjoint
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=tuple(range(9)))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('copy',type=int)
    parser.add_argument('j',type=int,choices=tuple(range(8)))
    parser.add_argument('target_label',choices=('16','128'))
    args=parser.parse_args()
    if args.label=='84':
        if args.branch not in ('84p','84n'):raise AssertionError('84 branch')
    elif args.branch!=args.label:raise AssertionError('external branch')
    if args.k not in (args.j,args.j+1):raise AssertionError('radical support')
    if args.k>=7:
        highest=BASE/f'theta12_source_highest_compact_k{args.k}_{args.label}_v1.json'
        binary=highest.with_suffix('.bin')
    else:
        highest=BASE/f'theta12_source_highest_k{args.k}_{args.label}.json'
        if not highest.exists():
            highest=BASE/f'theta12_source_highest_fast_k{args.k}_{args.label}.json'
    pair_path=BASE/f'theta11_pair_j{args.j}_{args.target_label}.json'
    data=json.loads(highest.read_text());target=json.loads(pair_path.read_text())
    w=json.loads(batch.W.read_text())
    if not (data['passed'] and target['passed'] and w['passed']):
        raise AssertionError('input receipts')
    if not 0<=args.copy<data['multiplicity']:raise AssertionError('copy index')
    if args.k>=7:
        assert data['basis_binary_sha256']==sha(binary)
        compact=read_compact(binary)
        words=columns_at_weight(12,args.k,SOURCE_TYPES[args.label])
        assert len(words)==compact['width']
        seed=[[[*radical],[*active],coefficient]
              for (radical,active),coefficient in
              zip(words,compact['vectors'][args.copy]) if coefficient]
    else:seed=data['basis'][args.copy]
    columns=[{'radical_degree':args.k,'copy':args.copy,'seed':seed}]
    summary,rows=batch.lowering.transport(args.label,columns)
    stem=f'theta12_direct_k{args.k}_{args.branch}_copy{args.copy}_j{args.j}_{args.target_label}'
    payload=BASE/f'{stem}_transport.json.gz'
    encoded=json.dumps({'schema':'direct-splitting-fourform330-theta12-direct-sector-transport-v1',
                        'rows':rows},separators=(',',':')).encode()
    with payload.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as zipped:
            zipped.write(encoded)
    _,inverse=batch.probe.actions()
    exterior_count=len(target['exterior_pivot_rows'])
    query=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors'][args.target_label]['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*exterior_count+exterior_copy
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
                        if cr or ci:query[smask][form].append((rowid,cr,ci))
    exts=list(itertools.combinations(range(9),{'36':2,'84':3,'126':4}[args.label]))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*len(exts)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        source_index=ext_index[paired]
        if mapped_forms[source_index] is not None:raise AssertionError('paired collision')
        mapped_forms[source_index]=[(batch.FORMS[form],*batch.image.gaussian(metric*coefficient))
                                    for form,coefficient in batch.image.vector_transport(ext,args.branch).items()]
    if any(x is None for x in mapped_forms):raise AssertionError('external coevaluation')
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=batch.scalar.frame();spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    values=[[Fraction(0),Fraction(0)] for _ in range(len(w['highest_covectors'][args.target_label]['covector_rows'])*exterior_count)]
    records=0;matched_masks=0;hits=0
    for ext_index,copyrows in enumerate(rows):
        source=copyrows[0]
        for radical,active,num,den in source:
            mask,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
            records+=1
            qform=query.get(mask)
            if qform is None:continue
            matched_masks+=1
            for form,er,ei in mapped_forms[ext_index]:
                for rowid,cr,ci in qform.get(form,()):
                    fr,fi=batch.multiply(phase_pair,(er,ei))
                    vr,vi=batch.multiply((fr,fi),(cr,ci))
                    values[rowid][0]+=Fraction(num*vr,den)
                    values[rowid][1]+=Fraction(num*vi,den)
                    hits+=1
    if records!=summary['support_by_copy'][0]:raise AssertionError('source support')
    adjoint_path=BASE/f'theta12_adjoint_k{args.k}_{args.branch}_j{args.j}_{args.target_label}.json'
    if not adjoint_path.exists():
        adjoint_path=BASE/f'theta12_symbol_k{args.k}_{args.branch}_j{args.j}_{args.target_label}_compact_v1.json'
    adjoint_sha=None
    if adjoint_path.exists():
        adj=json.loads(adjoint_path.read_text())
        if args.copy in adj['copies']:
            field=('projected_values_rational_pairs' if 'projected_values_rational_pairs' in adj
                   else 'projected_d0_values_rational_pairs')
            old=[tuple(Fraction(*x) for x in pair)
                 for pair in adj[field][adj['copies'].index(args.copy)]]
            if old!=[tuple(pair) for pair in values]:raise AssertionError('forward/adjoint mismatch')
            adjoint_sha=sha(adjoint_path)
    report={'schema':'direct-splitting-fourform330-theta12-direct-sector-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'physical_branch':args.branch,'copy':args.copy,
            'target_radical_degree':args.j,'target_type':args.target_label,
            'transport_summary':summary,'transport_payload':str(payload.relative_to(ROOT)),
            'transport_payload_sha256':sha(payload),
            'projected_d0_values_rational_pairs':[
                [[x.numerator,x.denominator] for x in pair] for pair in values],
            'source_records_checked':records,'source_masks_reaching_query':matched_masks,
            'action_hits':hits,'adjoint_receipt_sha256':adjoint_sha,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in
                        ((highest,pair_path,batch.W,batch.PHASE,batch.probe.ACTIONS,binary)
                         if args.k>=7 else
                         (highest,pair_path,batch.W,batch.PHASE,batch.probe.ACTIONS))},
            'boundary':'One exact forward-transport control on one complete invariant target sector. '
                       'It does not cover other source/target blocks or decide theta-twelve lift.'}
    out=BASE/f'{stem}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'adjoint_match':adjoint_sha is not None}),flush=True)


if __name__=='__main__':main()
