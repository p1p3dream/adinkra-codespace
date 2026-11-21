#!/usr/bin/env python3
"""Conservative 2^53 bound for the sampled vector-image arithmetic."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
JOINT = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_screen_v1.json'
SCALAR = BASE/'coupled_vector_320_transverse_third_s2_vector_k4_scalar_selected_image_v1.json'
VECTOR = BASE/'coupled_vector_320_transverse_third_s1_vector_k3_selected_image_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_exactness_audit_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    joint = json.loads(JOINT.read_text())
    scalar_stats = json.loads(SCALAR.read_text())['stats']
    vector_stats = json.loads(VECTOR.read_text())['stats']
    g,c,h = scalar.frame()
    gamma = [g[1]+g[6],g[1]-g[6]]+h
    metric = [1,-1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    max_action = 0
    for leg in range(11):
        raw = [np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected,_ = jet.project(raw,dual,metric)
        max_action = max(max_action,*(sum(map(abs,old.gaussian(value)))
                                      for matrix in projected for value in matrix.flat))
    assert max_action==10
    bounds = []
    for label,stats in zip(joint['vector_labels'],joint['image_stats']):
        source_support = stats[0]
        if label[0]=='scalar':
            original = next(x for x in scalar_stats
                            if x['copy']==label[2] and x['null_leg']==label[3])
        else:
            original = next(x for x in vector_stats if x['copy']==label[2])
        assembly = original['source_assembly_L1_bound']
        bound = source_support*assembly*max_action
        assert assembly<2**53 and bound<2**53
        bounds.append({'label':label,'source_support':source_support,
                       'source_assembly_L1_bound':assembly,
                       'per_target_L1_bound':bound})
    report = {'schema':'coupled-vector-320-s2-grade234-vector-joint-exactness-audit-v1',
              'passed':True,'projected_vector_action_max_coefficient_L1':max_action,
              'max_conservative_target_L1_bound':max(x['per_target_L1_bound'] for x in bounds),
              'channels':bounds,'exact_binary64_integer_limit':2**53,
              'bindings':{str(p.relative_to(ROOT)):sha(p)
                          for p in (JOINT,SCALAR,VECTOR,Path(__file__),Path(jet.__file__))},
              'boundary':'The prior source assembly bounds apply to the same abstract vector k3/k4 basis before target filtering. This conservative bound certifies integer-exact complex accumulation for the new sampled vector images, not full-coordinate closure.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'max_bound':report['max_conservative_target_L1_bound']}))

if __name__=='__main__':
    main()
