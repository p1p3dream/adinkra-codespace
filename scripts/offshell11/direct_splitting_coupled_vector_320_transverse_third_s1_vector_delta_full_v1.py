#!/usr/bin/env python3
"""Full integer replay of the s1 joint vector correction by radical grade."""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s2_combined_full_v4 as full
import direct_splitting_coupled_vector_320_transverse_third_offsample_probe_v1 as probe
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DELTA = BASE/'coupled_vector_320_transverse_third_s1_grade345_vector_joint_exact_v1.json'
PRIOR = BASE/'coupled_vector_320_transverse_third_s1_full_grade4_with_delta_spill_v3.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('grade',type=int,choices=(3,4,5))
    parser.add_argument('--capture-spill',action='store_true')
    args = parser.parse_args()
    grade = args.grade
    stem = f'coupled_vector_320_transverse_third_s1_vector_delta_full_grade{grade}_v1'
    output = BASE/(stem+'.json')
    payload = BASE/(stem+'.json.gz')
    assert not output.exists() and (not args.capture_spill or not payload.exists())
    delta = json.loads(DELTA.read_text())
    assert delta['passed'] and delta['exact_sample_residual_keys']==0
    scale = math.lcm(*(term[-1] for term in delta['exact_terms']))
    residual = {}
    bindings = {DELTA,Path(__file__),Path(probe.__file__),Path(filtered.__file__),
                Path(full.__file__),Path(jet.__file__),Path(adapter.__file__)}
    baseline_scale = None
    if grade==4:
        prior = json.loads(PRIOR.read_text())
        assert not prior['passed'] and prior['nonzero_full_residual_keys']==1634432
        binary = ROOT/prior['spill_payload']
        assert sha(binary)==prior['spill_payload_sha256']
        with gzip.open(binary,'rt') as handle:
            prior_rows = json.load(handle)['rows']
        assert len(prior_rows)==1634432
        residual = {(a,alpha,mask):(re*scale,im*scale)
                    for a,alpha,mask,re,im in prior_rows}
        baseline_scale = prior['integer_scale_relative_to_selected_defect']
        bindings.update((PRIOR,binary))
    else:
        zero = (BASE/'coupled_vector_320_transverse_third_s1_full_grade3_spill_v2.json'
                if grade==3 else
                BASE/'coupled_vector_320_transverse_third_s1_grade5_delta_full_v1.json')
        zero_receipt = json.loads(zero.read_text())
        assert zero_receipt['passed']
        bindings.add(zero)
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,h = scalar.frame()
    spinor = old.spinor_maps(g,c,phase,cd.charge_dual())
    gamma = [g[1]+g[6],g[1]-g[6]]+h
    metric = [1,-1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma,c,metric,dual)
    old_actions = {ext:[[(a,alpha,old.gaussian(value)) for a,alpha,value in row]
                        for row in beta] for ext,beta in old_actions.items()}
    vector_actions = {}
    for leg in range(11):
        raw = [np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected,_ = jet.project(raw,dual,metric)
        vector_actions[leg] = [[(a,alpha,old.gaussian(projected[a][alpha,beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha,beta]] for beta in range(32)]
    bindings.add(phase_path)
    highest_path = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    vector_path = BASE/'coupled_vector_320_theta8_vector_descent_k3_v1.json'
    vector = json.loads(vector_path.read_text())
    vector_binary = ROOT/vector['payload']
    assert sha(vector_binary)==vector['payload_sha256']
    with gzip.open(vector_binary,'rt') as handle:
        vector_rows = json.load(handle)['rows']
    bindings.update((highest_path,vector_path,vector_binary))
    allowed = full.GradeAllow((grade,grade+1))
    correction = {}
    cache = {}
    counts = Counter()
    for step,term in enumerate(delta['exact_terms'],1):
        *label,numerator,denominator = term
        kind = label[0]
        factor = numerator*(scale//denominator)
        if kind=='old':
            _,k,branch,copy = label
            if k not in (grade,grade+1): continue
            form = branch[:2] if branch.startswith('84') else branch
            rows = probe.transport_rows(1,k,branch,copy,cache,bindings)
            exts = list(itertools.combinations(range(9),lowering.transport.LENGTHS[form]))
            transformed = {ext:old.vector_transport(ext,branch) for ext in exts}
        elif kind=='scalar':
            _,k,copy,leg = label
            if k!=4 or k not in (grade,grade+1): continue
            rows = [[[radical,active,value,1] for radical,active,value in highest['basis'][copy]]]
            exts,transformed = [()],{():{leg:1}}
        elif kind=='vector9':
            _,k,copy = label
            if k!=5 or k not in (grade,grade+1): continue
            rows = [[[active,radical,numerator0,denominator0]
                     for radical,active,numerator0,denominator0 in row[copy]]
                    for row in vector_rows]
            exts = [(i,) for i in range(9)]
            transformed = {ext:{2+axis:coefficient
                                for axis,coefficient in adapter.vector_numerators(ext[0])}
                           for ext in exts}
        else:
            raise AssertionError(kind)
        source = filtered.filtered_source(rows,exts,transformed,spinor,allowed)
        for key,value in source.items():
            full.add_source(correction,key,value,factor)
        counts[kind] += len(source)
        del source
        print('delta',step,kind,'combined',len(correction),flush=True)
    for (ext,mask),value in correction.items():
        remaining = mask
        while remaining:
            bit = remaining&-remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask^bit
            if (target&65535).bit_count()!=grade: continue
            orientation = -1 if (mask&(bit-1)).bit_count()&1 else 1
            actions = vector_actions[ext] if isinstance(ext,int) else old_actions[ext]
            for a,alpha,coefficient in actions[beta]:
                z = probe.mul(value,coefficient)
                full.add_target(residual,(a,alpha,target),
                                (orientation*z[0],orientation*z[1]))
                counts['forward'] += 1
    report = {'schema':f'coupled-vector-320-s1-vector-delta-full-grade{grade}-v1',
              'passed':not residual,'radical_grade':grade,
              'delta_denominator_scale':scale,
              'baseline_integer_scale':baseline_scale,
              'source_support':len(correction),'records':dict(counts),
              'nonzero_full_residual_keys':len(residual),
              'mismatch_examples':[[*key,*value] for key,value in sorted(residual.items())[:12]],
              'arithmetic':'Gaussian integer conversion and arbitrary-precision integer target accumulation',
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in sorted(bindings)},
              'boundary':'Full-coordinate replay of one radical grade for the fixed s1 lower representatives and new joint vector correction. Other grades and physical tests remain separate.'}
    if args.capture_spill:
        encoded = json.dumps({'schema':report['schema']+'-spill-payload',
                              'rows':[[*key,*value] for key,value in sorted(residual.items())]},
                             separators=(',',':')).encode()
        with payload.open('wb') as raw:
            with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as z:
                z.write(encoded)
        report['spill_payload'] = str(payload.relative_to(ROOT))
        report['spill_payload_sha256'] = sha(payload)
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(output.relative_to(ROOT)),
                      'sha256':sha(output),'passed':report['passed'],
                      'nonzero':len(residual),'records':dict(counts)}),flush=True)

if __name__=='__main__':
    main()
