#!/usr/bin/env python3
"""Test vector-parent k4/k5 channels against the joint old-only obstruction."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s1_grade345_old_joint_nogo_v1 as joint
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = joint.BASE
OUT = BASE/'coupled_vector_320_transverse_third_s1_grade345_vector_joint_screen_v1.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s1_grade345_vector_joint_screen_v1.json.gz'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    old_labels, old_columns, rhs, bindings, counts = joint.load_joint()
    g4, _ = joint.read(joint.G4)
    g5, _ = joint.read(joint.G5)
    keys4 = {tuple(row[:3]) for row in g4['rhs']}
    keys5 = {tuple(row[:3]) for row in g5['rhs']}
    masks4 = {row[2] for row in keys4}
    masks5 = {row[2] for row in keys5}
    target_keys = keys4|keys5
    target_masks = masks4|masks5
    allowed4 = {mask|(1<<beta) for mask in masks4
                for beta in range(32) if not(mask>>beta&1)
                and ((mask|(1<<beta))&65535).bit_count()==4}
    allowed5 = {mask|(1<<beta) for mask in target_masks
                for beta in range(32) if not(mask>>beta&1)
                and ((mask|(1<<beta))&65535).bit_count()==5}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g,c,h = scalar.frame()
    spinor = old.spinor_maps(g,c,phase,cd.charge_dual())
    gamma = [g[1]+g[6],g[1]-g[6]]+h
    dual = [c@x@(-c) for x in gamma]
    metric = [1,-1]+[1]*9
    actions = {}
    for leg in range(11):
        raw = [np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected,_ = jet.project(raw,dual,metric)
        actions[leg] = [[(a,alpha,complex(projected[a][alpha,beta]))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha,beta]] for beta in range(32)]
    bindings.extend((phase_path,Path(__file__),Path(jet.__file__),Path(adapter.__file__)))
    labels, columns, stats = [], [], []
    highest_path = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    selected_path = BASE/'coupled_vector_320_transverse_third_s1_vector_k4_scalar_selected_image_v1.json'
    selected, selected_binary = joint.read(selected_path)
    selected_by_label = {(item['copy'],item['null_leg']):
                         joint.column(row for row in item['rows']
                                      if (row[2]&65535).bit_count()==3)
                         for item in selected['columns']}
    assert len(selected_by_label)==10
    bindings.extend((highest_path,selected_path,selected_binary))
    for copy, seed in enumerate(highest['basis']):
        source_rows = [[[radical,active,value,1] for radical,active,value in seed]]
        for leg in (0,1):
            source = filtered.filtered_source(source_rows,[()],{():{leg:1}},spinor,allowed4)
            image = screen.image(source,{leg:actions[leg]},keys4,masks4)
            column = selected_by_label[copy,leg]
            assert not (column.keys() & image.keys())
            column.update(image)
            labels.append(('scalar',4,copy,leg))
            columns.append(column)
            stats.append((len(source),len(image),len(column)))
            print('scalar',copy,leg,stats[-1],flush=True)
    vector_path = BASE/'coupled_vector_320_theta8_vector_descent_k3_v1.json'
    vector = json.loads(vector_path.read_text())
    vector_binary = ROOT/vector['payload']
    assert sha(vector_binary)==vector['payload_sha256']
    with gzip.open(vector_binary,'rt') as handle:
        vector_rows = json.load(handle)['rows']
    bindings.extend((vector_path,vector_binary))
    exts = [(i,) for i in range(9)]
    transformed = {ext:{2+axis:coefficient
                        for axis,coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    for copy in range(vector['copies']):
        records = [[[active,radical,numerator,denominator]
                    for radical,active,numerator,denominator in row[copy]]
                   for row in vector_rows]
        source = filtered.filtered_source(records,exts,transformed,spinor,allowed5)
        image = screen.image(source,actions,target_keys,target_masks)
        labels.append(('vector9',5,copy))
        columns.append(image)
        stats.append((len(source),len(image),len(image)))
        print('vector9',copy,stats[-1],flush=True)
    assert len(columns)==16
    ranks = {}
    for prime in (65521,65537):
        rank = sextic.rank_with_pivots(old_columns+columns,prime)[0]
        augmented = sextic.rank_with_pivots(old_columns+columns+[rhs],prime)[0]
        ranks[str(prime)] = [rank,augmented]
        print(prime,rank,augmented,flush=True)
    encoded = json.dumps({'schema':'coupled-vector-320-s1-grade345-vector-joint-payload-v1',
                          'labels':labels,
                          'columns':[[[*key,*value] for key,value in sorted(col.items())]
                                     for col in columns]},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as z:
            z.write(encoded)
    report = {'schema':'coupled-vector-320-s1-grade345-vector-joint-screen-v1',
              'passed':True,'old_channels':len(old_columns),
              'vector_channels':len(columns),'vector_labels':labels,
              'source_image_augmented_ranks':ranks,'image_stats':stats,
              'payload':str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256':sha(PAYLOAD),**counts,
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in bindings},
              'boundary':'Joint sampled necessary screen for fixed s1 representative, with all old k4/k5 plus vector k4 scalar and k5 vector9 channels. This does not prove full-coordinate closure or irreducibility.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'ranks':ranks}),flush=True)

if __name__=='__main__':
    main()
