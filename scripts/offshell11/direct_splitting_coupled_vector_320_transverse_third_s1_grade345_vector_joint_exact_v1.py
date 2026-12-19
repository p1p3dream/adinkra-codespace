#!/usr/bin/env python3
"""Exact rational solution of the fixed s1 grade-three/four/five joint screen."""
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s1_grade345_old_joint_nogo_v1 as joint
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = joint.BASE
IMAGE = BASE/'coupled_vector_320_transverse_third_s1_grade345_vector_joint_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_grade345_vector_joint_exact_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    old_labels,old_columns,rhs,bindings,counts = joint.load_joint()
    vector,binary = joint.read(IMAGE)
    vector_labels = [tuple(x) for x in vector['labels']]
    vector_columns = [joint.column(rows) for rows in vector['columns']]
    labels = [('old',*x) for x in old_labels]+vector_labels
    columns = old_columns+vector_columns
    assert len(columns)==77
    bindings.extend((IMAGE,binary,Path(__file__)))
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
    report = {'schema':'coupled-vector-320-s1-grade345-vector-joint-exact-v1',
              'passed':bad==0,'exact_sample_residual_keys':bad,
              'old_channels':len(old_columns),'vector_channels':len(vector_columns),
              'source_image_augmented_ranks':ranks,'exact_rank':rank,
              'exact_terms':[[*labels[j],value.numerator,value.denominator]
                             for j,value in zip(chosen,coefficients) if value],
              **counts,
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in bindings},
              'boundary':'Exact cancellation only on selected grade-three and sampled grade-four/five coordinates for fixed lower representatives. Full-coordinate replay and other source freedoms remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':bad==0,'bad':bad,
                      'terms':len(report['exact_terms']),'ranks':ranks}),flush=True)

if __name__=='__main__':
    main()
