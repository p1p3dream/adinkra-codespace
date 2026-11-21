#!/usr/bin/env python3
"""Exact outer theta-seven row probe of two selected theta-eight candidates.

This is a necessary-row test only. It combines source coefficients while
streaming original abstract transport, without materializing physical arrays.
"""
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
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
KERNEL = BASE / 'theta8_leading_selected_kernel_n180.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare():
    phase = json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    actions = sextic.projected_actions(gamma, c, [1, -1] + [1]*9,
                                        [c @ x @ (-c) for x in gamma])
    return spinor, actions


def transport_path(k, label, copy):
    matches=[]
    paths=list(BASE.glob(f'theta8_leading_transport_k{k}_{label}_*.json'))
    paths+=list(BASE.glob(f'theta8_transport_k{k}_{label}_*.json'))
    for path in paths:
        report=json.loads(path.read_text())
        if copy in report.get('copies',[]):
            matches.append((path,report))
    if not matches:
        raise AssertionError(('missing transport',k,label,copy))
    matches.sort(key=lambda item:(0 if 'leading_transport' in item[0].name else 1,
                                  item[0].name))
    return matches[0]


def mapped_mask(radial, active, spinor):
    mapped=[spinor[0][i] for i in radial]+[spinor[1][i] for i in active]
    labels=[i for i,_ in mapped]
    sign=image.sign(labels)
    if not sign:
        raise AssertionError('spinor collision')
    factor=complex(sign)
    for _,phase in mapped:
        factor*=complex(*phase)
    return sum(1<<i for i in labels), image.gaussian(factor)


def sample_rows(k,label,copy,spinor,actions,target_radical,count):
    path,receipt=transport_path(k,label,copy)
    payload_path=ROOT/receipt['payload']
    if sha(payload_path)!=receipt['payload_sha256']:
        raise AssertionError('transport hash')
    with gzip.open(payload_path,'rt') as handle:
        payload=json.load(handle)['rows']
    exts=list(itertools.combinations(range(9),lowering.LENGTHS[label]))
    branch=label if label!='84' else ('84p' if label=='84p' else '84n')
    # The transport file records label 84 and has two physical branches.
    if label=='84':
        branch='84p' if target_radical==2 else '84n'
    transformed={ext:image.vector_transport(ext,branch) for ext in exts}
    index={ext:i for i,ext in enumerate(exts)}
    local=receipt['copies'].index(copy)
    candidates=set()
    for ext in exts:
        paired,_=image.inverse_form_metric(ext)
        for radial,active,num,den in payload[index[paired]][local]:
            mask,_=mapped_mask(radial,active,spinor)
            for beta in range(32):
                if not (mask>>beta)&1:
                    continue
                target=mask^(1<<beta)
                if (target&65535).bit_count()!=target_radical:
                    continue
                for form in transformed[ext]:
                    for a,alpha,coefficient in actions[form][beta]:
                        if coefficient:
                            candidates.add((a,alpha,target))
            if len(candidates)>count*20:
                break
        if len(candidates)>count*20:
            break
    if len(candidates)<count:
        raise AssertionError(('too few sampled rows',len(candidates),target_radical))
    return sorted(candidates,key=lambda row:(hashlib.blake2b(str(row).encode(),digest_size=8).digest(),row))[:count]


def reverse_action(rows,actions):
    reverse=defaultdict(list)
    for form,by_beta in actions.items():
        for beta,entries in enumerate(by_beta):
            for a,alpha,coefficient in entries:
                re,im=image.gaussian(coefficient)
                if re or im:
                    reverse[a,alpha,beta].append((form,re,im))
    q=defaultdict(list)
    for row_index,(a,alpha,target) in enumerate(rows):
        for beta in range(32):
            if target>>beta&1:
                continue
            source=target|(1<<beta)
            orientation=-1 if (source&((1<<beta)-1)).bit_count()&1 else 1
            for form,re,im in reverse[a,alpha,beta]:
                q[form,source].append((row_index,orientation*re,orientation*im))
    return q


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--joint-j2',action='store_true')
    args=parser.parse_args()
    kernel_path=(BASE/'theta8_leading_joint_j2_kernel.json' if args.joint_j2
                 else KERNEL)
    kernel=json.loads(kernel_path.read_text())
    if not kernel['passed'] or kernel['source_columns'] not in (180,212):
        raise AssertionError('kernel receipt')
    witnesses=(kernel['witnesses'] if args.joint_j2 else
               kernel['exact_scalar_positive_selected_kernel_witnesses'])
    spinor,actions=prepare()
    rows=(sample_rows(3,'84',0,spinor,actions,2,100)+
          sample_rows(5,'84',1,spinor,actions,5,100))
    if len(set(rows))!=200:
        raise AssertionError('duplicate sampled rows')
    q=reverse_action(rows,actions)
    needed_masks={mask for _,mask in q}
    outputs=[[Fraction(0),Fraction(0)] for _ in rows]
    all_outputs=[]
    bindings={str(kernel_path.relative_to(ROOT)):sha(kernel_path)}
    for witness in witnesses:
        outputs=[[Fraction(0),Fraction(0)] for _ in rows]
        grouped=defaultdict(list)
        for k,branch,copy,coefficient in witness['coefficients']:
            label='84' if branch in ('84p','84n') else branch
            path,receipt=transport_path(k,label,copy)
            grouped[path].append((branch,copy,coefficient))
        hits=0
        for path,terms in grouped.items():
            receipt=json.loads(path.read_text())
            payload_path=ROOT/receipt['payload']
            if sha(payload_path)!=receipt['payload_sha256']:
                raise AssertionError('payload hash')
            bindings[str(path.relative_to(ROOT))]=sha(path)
            bindings[str(payload_path.relative_to(ROOT))]=sha(payload_path)
            with gzip.open(payload_path,'rt') as handle:
                payload=json.load(handle)['rows']
            exts=list(itertools.combinations(range(9),lowering.LENGTHS[receipt['label']]))
            index={ext:i for i,ext in enumerate(exts)}
            for branch,copy,weight in terms:
                local=receipt['copies'].index(copy)
                transformed={ext:image.vector_transport(ext,branch) for ext in exts}
                for ext in exts:
                    paired,metric=image.inverse_form_metric(ext)
                    forms=transformed[ext]
                    for radial,active,num,den in payload[index[paired]][local]:
                        mask,(mr,mi)=mapped_mask(radial,active,spinor)
                        if mask not in needed_masks:
                            continue
                        for form,external in forms.items():
                            action=q.get((form,mask))
                            if not action:
                                continue
                            er,ei=image.gaussian(external)
                            vr=mr*er-mi*ei
                            vi=mr*ei+mi*er
                            coefficient=Fraction(weight*metric*num,den)
                            for row,qr,qi in action:
                                outputs[row][0]+=coefficient*(vr*qr-vi*qi)
                                outputs[row][1]+=coefficient*(vr*qi+vi*qr)
                                hits+=1
        encoded=[[[x.numerator,x.denominator] for x in pair] for pair in outputs]
        all_outputs.append({'nonzero_rows':sum(pair!=[0,0] for pair in outputs),
                            'j2_nonzero':sum(pair!=[0,0] for pair in outputs[:100]),
                            'j5_nonzero':sum(pair!=[0,0] for pair in outputs[100:]),
                            'action_hits':hits,'values':encoded})
    report={'schema':'direct-splitting-fourform330-320-theta8-leading-outer-probe-v1',
            'passed':True,'rows':[list(row) for row in rows],
            'witness_outputs':all_outputs,'bindings':bindings,
            'boundary':'Only 200 deterministic outer j2/j5 target coordinates of two '
                       'selected-kernel witnesses. A nonzero value rejects the '
                       'fixed witness as a full symbol vector, but other source '
                       'channels or linear combinations may repair it.'}
    out=BASE/('theta8_leading_joint_j2_outer_probe.json' if args.joint_j2
              else 'theta8_leading_outer_probe.json')
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'witnesses':[{k:v for k,v in item.items() if k!='values'}
                                   for item in all_outputs]}))


if __name__=='__main__':
    main()
