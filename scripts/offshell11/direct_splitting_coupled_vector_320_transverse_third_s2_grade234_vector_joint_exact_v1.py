#!/usr/bin/env python3
"""Exact rational solution of the fixed s2 grade-two/three/four joint screen."""
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s2_grade234_old_joint_v1 as joint
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = joint.BASE
IMAGE = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade234_vector_joint_exact_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    grade3,binary3 = joint.read(joint.G3)
    grade2,binary2 = joint.read(joint.G2)
    old_labels = [tuple(x) for x in grade3['labels']]
    old_columns = [joint.column(rows) for rows in grade3['columns']]
    assert len(old_columns)==61
    by_label = dict(zip(old_labels,old_columns))
    rhs = joint.column(grade3['rhs'])
    bindings = [joint.G3,binary3,joint.G2,binary2,Path(__file__)]
    count2 = 0
    for label,rows in zip(grade2['labels'],grade2['columns']):
        key = tuple(label)
        if key[0]!=3: continue
        other = joint.column(rows)
        assert not (by_label[key].keys() & other.keys())
        by_label[key].update(other)
        count2 += 1
    assert count2==27
    count4 = 0
    for path in BASE.glob('coupled_transverse_third_s2_selected_k4_*.json'):
        receipt = json.loads(path.read_text())
        binary = ROOT/receipt['payload']
        assert receipt['passed'] and sha(binary)==receipt['payload_sha256']
        import gzip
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
    vector,binary_vector = joint.read(IMAGE)
    vector_labels = [tuple(x) for x in vector['labels']]
    vector_columns = [joint.column(rows) for rows in vector['columns']]
    labels = [('old',*x) for x in old_labels]+vector_labels
    columns = old_columns+vector_columns
    assert len(columns)==77
    bindings.extend((IMAGE,binary_vector))
    ranks = {}
    for prime in (65521,65537):
        ranks[str(prime)] = [sextic.rank_with_pivots(columns,prime)[0],
                             sextic.rank_with_pivots(columns+[rhs],prime)[0]]
    assert all(a==b for a,b in ranks.values())
    rank,pivots,chosen = sextic.rank_with_pivots(columns,65521)
    matrix = [[columns[j].get(key,(0,0))[component]
               for j in chosen] for key,component in pivots]
    target = [-rhs.get(key,(0,0))[component] for key,component in pivots]
    coefficients = solve(matrix,target)
    residual = defaultdict(lambda:[Fraction(0),Fraction(0)])
    for key,pair in rhs.items():
        residual[key][0] += pair[0]
        residual[key][1] += pair[1]
    for j,coefficient in zip(chosen,coefficients):
        if coefficient:
            for key,pair in columns[j].items():
                residual[key][0] += coefficient*pair[0]
                residual[key][1] += coefficient*pair[1]
    bad = sum(bool(x or y) for x,y in residual.values())
    report = {'schema':'coupled-vector-320-s2-grade234-vector-joint-exact-v1',
              'passed':bad==0,'exact_sample_residual_keys':bad,
              'old_channels':len(old_columns),'vector_channels':len(vector_columns),
              'source_image_augmented_ranks':ranks,'exact_rank':rank,
              'exact_terms':[[*labels[j],x.numerator,x.denominator]
                             for j,x in zip(chosen,coefficients) if x],
              'grade2_sampled_rows':len(grade2['rhs']),
              'grade3_sampled_rows':len(grade3['rhs']),
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in bindings},
              'boundary':'Exact cancellation only on sampled grade-two/three and original selected grade-four coordinates for fixed lower representatives. Full-coordinate replay and other source freedoms remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':bad==0,'bad':bad,
                      'terms':len(report['exact_terms']),'ranks':ranks}),flush=True)

if __name__=='__main__':
    main()
