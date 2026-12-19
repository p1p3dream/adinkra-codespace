#!/usr/bin/env python3
"""Exact central selected P320 theta derivative without dense physical source."""
import argparse
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
ROWS = BASE / 'theta8_leading_selected_rows.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse_action(rows, actions):
    reverse = defaultdict(list)
    for form, by_beta in actions.items():
        for beta, entries in enumerate(by_beta):
            for a, alpha, coefficient in entries:
                re, im = prior.gaussian(coefficient)
                if re or im:
                    reverse[a, alpha, beta].append((form, re, im))
    q = defaultdict(list)
    for row_index, (a, alpha, target) in enumerate(rows):
        for beta in range(32):
            if target >> beta & 1:
                continue
            source = target | (1 << beta)
            orientation = -1 if (source & ((1 << beta)-1)).bit_count() & 1 else 1
            for form, re, im in reverse[a,alpha,beta]:
                q[form,source].append((row_index, orientation*re,
                                       orientation*im))
    return q


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    args=parser.parse_args()
    receipt_path=ROOT / args.transport_receipt
    receipt=json.loads(receipt_path.read_text())
    if not receipt['passed'] or 'skipped_by_structural_support' in receipt:
        raise AssertionError('no physical transport')
    k=receipt['k'];label=receipt['label']
    if k not in (3,4,5):
        raise AssertionError('central source radical degree')
    row_receipt=json.loads(ROWS.read_text())
    if not row_receipt['passed']:
        raise AssertionError('unpassed selected rows')
    rows=[tuple(row) for row in row_receipt['rows']]
    phase=json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=prior.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                     [c@x@(-c) for x in gamma])
    q=reverse_action(rows,actions)
    needed_masks={mask for _,mask in q}
    payload_path=ROOT / receipt['payload']
    if sha(payload_path)!=receipt['payload_sha256']:
        raise AssertionError('transport payload hash')
    with gzip.open(payload_path,'rt') as handle:
        payload=json.load(handle)['rows']
    exts=list(itertools.combinations(range(9),lowering.LENGTHS[label]))
    if len(payload)!=len(exts):
        raise AssertionError('external row count')
    ext_index={ext:i for i,ext in enumerate(exts)}
    branches=('84p','84n') if label=='84' else (label,)
    columns=[]
    for branch in branches:
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        for local,copy in enumerate(receipt['copies']):
            output=defaultdict(lambda:[Fraction(0),Fraction(0)])
            source_hits=0;action_hits=0
            for ext in exts:
                paired,metric=prior.inverse_form_metric(ext)
                records=payload[ext_index[paired]][local]
                forms=transformed[ext]
                for radical,active,num,den in records:
                    mapped=[spinor[0][i] for i in radical]+[
                        spinor[1][i] for i in active]
                    labels=[i for i,_ in mapped]
                    orientation=prior.sign(labels)
                    if not orientation:
                        raise AssertionError('spinor collision')
                    mask=sum(1<<i for i in labels)
                    if mask not in needed_masks:
                        continue
                    source_hits+=1
                    factor=complex(metric*num*orientation)
                    for _,phase_factor in mapped:
                        factor*=complex(*phase_factor)
                    fr,fi=prior.gaussian(factor)
                    for form,external in forms.items():
                        actions_for_key=q.get((form,mask))
                        if not actions_for_key:
                            continue
                        er,ei=prior.gaussian(external)
                        vr=fr*er-fi*ei;vi=fr*ei+fi*er
                        for row_index,qr,qi in actions_for_key:
                            output[row_index][0]+=Fraction(vr*qr-vi*qi,den)
                            output[row_index][1]+=Fraction(vr*qi+vi*qr,den)
                            action_hits+=1
            sparse=[]
            for row_index,pair in sorted(output.items()):
                if pair==[0,0]:
                    continue
                sparse.append([row_index,*[[x.numerator,x.denominator]
                                           for x in pair]])
            columns.append({'branch':branch,'k':k,'copy':copy,
                            'rows':sparse,'source_record_hits':source_hits,
                            'action_terms':action_hits})
            print(json.dumps({'branch':branch,'k':k,'copy':copy,
                              'support':len(sparse),'source_hits':source_hits,
                              'action_terms':action_hits}),flush=True)
    stem=receipt_path.stem.replace('transport','selected_symbol')
    out=BASE/f'{stem}.json.gz'
    report_path=BASE/f'{stem}.json'
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta8-leading-selected-symbol-payload-v1',
                        'columns':columns},separators=(',',':')).encode()
    with out.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,
                           compresslevel=6) as zipped:
            zipped.write(encoded)
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-selected-symbol-v1',
        'passed':True,'k':k,'label':label,'copies':receipt['copies'],
        'branches':list(branches),'selected_rows':len(rows),
        'reverse_source_keys':len(q),'reverse_source_masks':len(needed_masks),
        'column_supports':[len(column['rows']) for column in columns],
        'source_record_hits':[column['source_record_hits'] for column in columns],
        'action_terms':[column['action_terms'] for column in columns],
        'payload':str(out.relative_to(ROOT)),'payload_sha256':sha(out),
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (receipt_path,payload_path,ROWS)},
        'boundary':'Exact projected derivative on 4000 pilot-selected central '
                   'target rows only. A selected-row relation is necessary, '
                   'not sufficient, for the full theta-eight symbol kernel.',
    }
    report_path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(report_path.relative_to(ROOT)),
                      'sha256':sha(report_path),'payload_sha256':sha(out),
                      'column_supports':report['column_supports']}),flush=True)


if __name__=='__main__':main()
