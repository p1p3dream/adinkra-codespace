#!/usr/bin/env python3
"""Test a six-row exact scalar dual against one original transport batch."""
import argparse
import gzip
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_leading_symbol as symbol
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CANDIDATE=BASE/'theta8_leading_dual_candidate_n41.json'
ROWS=BASE/'theta8_leading_selected_rows.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    args=parser.parse_args()
    transport_path=ROOT/args.transport_receipt
    transport=json.loads(transport_path.read_text())
    if not transport['passed'] or 'skipped_by_structural_support' in transport:
        raise AssertionError('no transported source')
    l_path=BASE/(transport_path.stem.replace('transport','l_probe')+'.json')
    l=json.loads(l_path.read_text())
    candidate=json.loads(CANDIDATE.read_text())
    if not candidate['passed'] or candidate['source_columns']!=41:
        raise AssertionError('unpassed 41-column candidate')
    all_rows=json.loads(ROWS.read_text())['rows']
    row_ids=sorted({weight[0] for item in candidate['coordinate_functionals']
                    for weight in item['row_weights']})
    if len(row_ids)!=6:
        raise AssertionError('not the six-row candidate')
    rows=[tuple(all_rows[i]) for i in row_ids]
    row_index={old:new for new,old in enumerate(row_ids)}
    phase=json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=prior.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                     [c@x@(-c) for x in gamma])
    q=symbol.reverse_action(rows,actions)
    needed_masks={mask for _,mask in q}
    payload_path=ROOT/transport['payload']
    if sha(payload_path)!=transport['payload_sha256']:
        raise AssertionError('transport payload hash')
    with gzip.open(payload_path,'rt') as handle:
        payload=json.load(handle)['rows']
    label=transport['label']
    branches=('84p','84n') if label=='84' else (label,)
    exts=list(itertools.combinations(range(9),lowering.LENGTHS[label]))
    ext_index={ext:i for i,ext in enumerate(exts)}
    records=[]
    for branch in branches:
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        for local,copy in enumerate(transport['copies']):
            selected=[[Fraction(0),Fraction(0)] for _ in rows]
            hits=0
            for ext in exts:
                paired,metric=prior.inverse_form_metric(ext)
                forms=transformed[ext]
                for radical,active,num,den in payload[ext_index[paired]][local]:
                    mapped=[spinor[0][i] for i in radical]+[
                        spinor[1][i] for i in active]
                    labels=[i for i,_ in mapped]
                    orientation=prior.sign(labels)
                    if not orientation:raise AssertionError('spinor collision')
                    mask=sum(1<<i for i in labels)
                    if mask not in needed_masks:continue
                    factor=complex(metric*num*orientation)
                    for _,phase_factor in mapped:
                        factor*=complex(*phase_factor)
                    fr,fi=prior.gaussian(factor)
                    for form,external in forms.items():
                        acts=q.get((form,mask))
                        if not acts:continue
                        er,ei=prior.gaussian(external)
                        vr=fr*er-fi*ei;vi=fr*ei+fi*er
                        for row,qr,qi in acts:
                            selected[row][0]+=Fraction(vr*qr-vi*qi,den)
                            selected[row][1]+=Fraction(vr*qi+vi*qr,den)
                            hits+=1
            li=branches.index(branch)*len(transport['copies'])+local
            if 'column_labels' in l and l['column_labels'][li]!=[branch,copy]:
                raise AssertionError('L branch-copy order')
            expected=[Fraction(*item[0]) for item in l['coordinate_values'][li]]
            response=[]
            for item in candidate['coordinate_functionals']:
                value=sum(Fraction(num,den)*selected[row_index[row]][component]
                          for row,component,num,den in item['row_weights'])
                response.append(value)
            residual=[response[j]-expected[j] for j in range(2)]
            records.append({'branch':branch,'k':transport['k'],'copy':copy,
                            'source_action_hits':hits,
                            'selected_row_values':[[[x.numerator,x.denominator]
                                                    for x in pair] for pair in selected],
                            'L_values':[[x.numerator,x.denominator] for x in expected],
                            'dual_responses':[[x.numerator,x.denominator] for x in response],
                            'residuals':[[x.numerator,x.denominator] for x in residual]})
    passed=all(all(value==[0,1] for value in row['residuals'])
               for row in records)
    out=BASE/(transport_path.stem.replace('transport','dual_replay')+'.json')
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-dual-replay-v1',
        'passed':passed,'candidate_source_columns':41,
        'selected_row_indices':row_ids,'columns':records,
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (transport_path,payload_path,l_path,CANDIDATE,ROWS)},
        'boundary':'Exact six-row dual replay on this transport batch only. '
                   'A passed batch extends the candidate identity, not a '
                   'full180-channel theorem or full symbol-kernel result.',
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'passed':passed,
                      'columns':len(records),
                      'first_bad':next((row['copy'] for row in records
                                        if any(x!=[0,1] for x in row['residuals'])),None)}),flush=True)


if __name__=='__main__':main()
