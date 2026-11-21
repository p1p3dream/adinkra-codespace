#!/usr/bin/env python3
"""Add vector-parent k3/k4 channels to the fixed s2 grade-2/3/4 joint screen."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s2_grade234_old_joint_v1 as joint
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = joint.BASE
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_screen_v1.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_screen_v1.json.gz'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    grade3,binary3 = joint.read(joint.G3)
    grade2,binary2 = joint.read(joint.G2)
    old_labels = [tuple(x) for x in grade3['labels']]
    old_columns = [joint.column(rows) for rows in grade3['columns']]
    by_label = dict(zip(old_labels,old_columns))
    assert len(old_columns)==61
    rhs = joint.column(grade3['rhs'])
    bindings = [joint.G3,binary3,joint.G2,binary2,Path(__file__),
                Path(jet.__file__),Path(adapter.__file__)]
    for label,rows in zip(grade2['labels'],grade2['columns']):
        key = tuple(label)
        if key[0]==3:
            other = joint.column(rows)
            assert not (by_label[key].keys() & other.keys())
            by_label[key].update(other)
    count4 = 0
    for path in BASE.glob('coupled_transverse_third_s2_selected_k4_*.json'):
        receipt = json.loads(path.read_text())
        binary = ROOT/receipt['payload']
        assert receipt['passed'] and sha(binary)==receipt['payload_sha256']
        with gzip.open(binary,'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            key = (item['k'],item['branch'],item['copy'])
            other = joint.column(row for row in item['rows']
                                 if (row[2]&65535).bit_count()==4)
            assert not (by_label[key].keys() & other.keys())
            by_label[key].update(other)
            count4 += 1
        bindings.extend((path,binary))
    assert count4==34
    keys2 = {tuple(row[:3]) for row in grade2['rhs']}
    keys3 = {tuple(row[:3]) for row in grade3['rhs']}
    masks2 = {key[2] for key in keys2}
    masks3 = {key[2] for key in keys3}
    target_keys = keys2|keys3
    target_masks = masks2|masks3
    allowed3 = {mask|(1<<beta) for mask in target_masks
                for beta in range(32) if not(mask>>beta&1)
                and ((mask|(1<<beta))&65535).bit_count()==3}
    allowed4 = {mask|(1<<beta) for mask in masks3
                for beta in range(32) if not(mask>>beta&1)
                and ((mask|(1<<beta))&65535).bit_count()==4}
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
    bindings.append(phase_path)
    labels,columns,stats = [],[],[]
    vector_path = BASE/'coupled_vector_320_theta8_vector_descent_k3_v1.json'
    vector = json.loads(vector_path.read_text())
    vector_binary = ROOT/vector['payload']
    assert sha(vector_binary)==vector['payload_sha256']
    with gzip.open(vector_binary,'rt') as handle:
        vector_rows = json.load(handle)['rows']
    exts = [(i,) for i in range(9)]
    transformed = {ext:{2+axis:coefficient
                        for axis,coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    for copy in range(vector['copies']):
        records = [row[copy] for row in vector_rows]
        source = filtered.filtered_source(records,exts,transformed,spinor,allowed3)
        image = screen.image(source,actions,target_keys,target_masks)
        labels.append(('vector9',3,copy))
        columns.append(image)
        stats.append((len(source),len(image)))
        print('vector9',copy,stats[-1],flush=True)
    bindings.extend((vector_path,vector_binary))
    highest_path = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    selected_path = BASE/'coupled_vector_320_transverse_third_s2_vector_k4_scalar_selected_image_v1.json'
    selected,binary_selected = joint.read(selected_path)
    selected_by_label = {(item['copy'],item['null_leg']):
                         joint.column(row for row in item['rows']
                                      if (row[2]&65535).bit_count()==4)
                         for item in selected['columns']}
    assert len(selected_by_label)==10
    bindings.extend((highest_path,selected_path,binary_selected))
    for copy,seed in enumerate(highest['basis']):
        records = [[[radical,active,value,1] for radical,active,value in seed]]
        for leg in (0,1):
            source = filtered.filtered_source(records,[()],{():{leg:1}},spinor,allowed4)
            image = screen.image(source,{leg:actions[leg]},keys3,masks3)
            column = selected_by_label[copy,leg]
            assert not (column.keys() & image.keys())
            column.update(image)
            labels.append(('scalar',4,copy,leg))
            columns.append(column)
            stats.append((len(source),len(column)))
            print('scalar',copy,leg,stats[-1],flush=True)
    assert len(columns)==16
    ranks = {}
    for prime in (65521,65537):
        ranks[str(prime)] = [sextic.rank_with_pivots(old_columns+columns,prime)[0],
                             sextic.rank_with_pivots(old_columns+columns+[rhs],prime)[0]]
        print(prime,ranks[str(prime)],flush=True)
    encoded = json.dumps({'schema':'coupled-vector-320-s2-grade234-vector-joint-payload-v1',
                          'labels':labels,
                          'columns':[[[*key,*pair] for key,pair in sorted(col.items())]
                                     for col in columns]},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as z:
            z.write(encoded)
    report = {'schema':'coupled-vector-320-s2-grade234-vector-joint-screen-v1',
              'passed':True,'old_channels':61,'vector_channels':16,
              'vector_labels':labels,'image_stats':stats,
              'source_image_augmented_ranks':ranks,
              'payload':str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256':sha(PAYLOAD),
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in bindings},
              'boundary':'Joint sampled necessary screen for fixed s2 representative preserving grade-two and grade-four rows. Full-coordinate repair and other representatives remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'ranks':ranks}),flush=True)

if __name__=='__main__':
    main()
