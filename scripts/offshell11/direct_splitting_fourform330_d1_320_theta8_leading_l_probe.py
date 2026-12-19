#!/usr/bin/env python3
"""Evaluate two complete theta-six scalar coordinates on a theta-eight batch."""
import argparse
import gzip
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as transport
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def allowed_source_masks(targets, spinor, k):
    inverse = []
    for half in (0, 1):
        table = {}
        for abstract, (physical, phase) in enumerate(spinor[half]):
            if physical in table or not phase:
                raise AssertionError('nonmonomial spinor map')
            table[physical] = abstract
        inverse.append(table)
    allowed = {}
    for target_index, mask in enumerate(targets):
        required = []
        for half in (0, 1):
            physical = [i for i in range(16*half, 16*half+16)
                        if mask >> i & 1]
            if len(physical) != 3:
                raise AssertionError('target is not radical3/active3')
            required.append(tuple(sorted(inverse[half][i] for i in physical)))
        radial, active = required
        radial_add = k-3
        active_add = (8-k)-3
        for ra in itertools.combinations(sorted(set(range(16))-set(radial)),radial_add):
            for aa in itertools.combinations(sorted(set(range(16))-set(active)),active_add):
                key = (tuple(sorted(radial+ra)),tuple(sorted(active+aa)))
                allowed.setdefault(key, []).append(target_index)
    return allowed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    args = parser.parse_args()
    receipt_path = ROOT / args.transport_receipt
    receipt = json.loads(receipt_path.read_text())
    if not receipt['passed'] or 'skipped_by_structural_support' in receipt:
        raise AssertionError('no transport payload')
    k = receipt['k']
    if k not in (3,4,5):
        raise AssertionError('L scalar can only see k3..5')
    label = receipt['label']
    target_path = BASE / 'theta8_leading_scalar_target.json'
    targets = json.loads(target_path.read_text())['coordinate_masks']
    phase = json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    allowed = allowed_source_masks(targets, spinor, k)
    gamma = [g[1]+g[6], g[1]-g[6]] + h
    metric = [1,-1]+[1]*9
    b = {form: jet.matrices(gamma,c,metric,form)[0]
         for form in itertools.combinations(range(11),4)}
    payload_path = ROOT / receipt['payload']
    if sha(payload_path) != receipt['payload_sha256']:
        raise AssertionError('payload hash')
    with gzip.open(payload_path,'rt') as handle:
        payload = json.load(handle)['rows']
    length = transport.LENGTHS[label]
    exts = list(itertools.combinations(range(9), length))
    if len(payload) != len(exts):
        raise AssertionError('external rows')
    ext_index = {ext:i for i,ext in enumerate(exts)}
    branches=('84p','84n') if label=='84' else (label,)
    values=[];column_labels=[]
    candidate_records = 0
    action_terms = 0
    for branch in branches:
        transformed = {ext:image.vector_transport(ext,branch) for ext in exts}
        branch_values = [[[Fraction(0),Fraction(0)] for _ in targets]
                         for _ in receipt['copies']]
        for ext in exts:
            paired, scale = image.inverse_form_metric(ext)
            rows = payload[ext_index[paired]]
            forms = transformed[ext]
            for local, records in enumerate(rows):
                for radial,active,numerator,denominator in records:
                    matches = allowed.get((tuple(radial),tuple(active)))
                    if not matches:
                        continue
                    candidate_records += 1
                    mapped = [spinor[0][i] for i in radial]+[
                        spinor[1][i] for i in active]
                    labels = [i for i,_ in mapped]
                    orientation = image.sign(labels)
                    if not orientation:
                        raise AssertionError('spinor collision')
                    mask = sum(1<<i for i in labels)
                    spinor_factor = complex(orientation)
                    for _,pair in mapped:
                        spinor_factor *= complex(*pair)
                    coefficient = Fraction(scale*numerator,denominator)
                    for target_index in matches:
                        target = targets[target_index]
                        if mask & target != target:
                            raise AssertionError('inverse mask mismatch')
                        extra = mask^target
                        if extra.bit_count()!=2:
                            raise AssertionError('wrong derivative grade')
                        first=(extra&-extra).bit_length()-1
                        second=(extra^(1<<first)).bit_length()-1
                        pos1=(mask&((1<<first)-1)).bit_count()
                        pos2=(mask&((1<<second)-1)).bit_count()
                        derivative_sign=-1 if (pos1+pos2-1)&1 else 1
                        for form,form_value in forms.items():
                            factor=spinor_factor*form_value*b[form][first,second]
                            if not factor:
                                continue
                            real,imag=image.gaussian(factor)
                            branch_values[local][target_index][0] += coefficient*derivative_sign*real
                            branch_values[local][target_index][1] += coefficient*derivative_sign*imag
                            action_terms += 1
        values.extend(branch_values)
        column_labels.extend([[branch,copy] for copy in receipt['copies']])
    encoded = [[[[z.numerator,z.denominator] for z in pair]
                for pair in column] for column in values]
    stem=receipt_path.stem.replace('transport','l_probe')
    out=BASE/f'{stem}.json'
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-L-probe-v1',
        'passed':True,'k':k,'label':label,'copies':receipt['copies'],
        'branches':list(branches),'column_labels':column_labels,
        'coordinate_masks':targets,'coordinate_values':encoded,
        'allowed_abstract_masks':len(allowed),
        'candidate_records':candidate_records,'nonzero_action_terms':action_terms,
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (receipt_path,payload_path,target_path)},
        'boundary':'Exact two-coordinate L330 leading scalar contraction for this '
                   'transport batch only. No P320 symbol kernel or first lift.',
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':receipt['copies'],'coordinate_values':encoded,
                      'candidate_records':candidate_records,
                      'nonzero_action_terms':action_terms}),flush=True)


if __name__=='__main__':main()
