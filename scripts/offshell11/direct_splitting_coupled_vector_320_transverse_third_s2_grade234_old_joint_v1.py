#!/usr/bin/env python3
"""Joint old k3/k4 repair screen for the fixed s2 grade-three spill."""
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
G3 = BASE/'coupled_vector_320_transverse_third_s2_grade3_old_spill_screen_v1.json'
G2 = BASE/'coupled_vector_320_transverse_third_s2_grade2_old_spill_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade234_old_joint_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    binary = ROOT/receipt['payload']
    assert sha(binary)==receipt['payload_sha256']
    with gzip.open(binary,'rt') as handle:
        payload = json.load(handle)
    return payload,binary

def column(rows):
    return {(a,alpha,mask):(re,im) for a,alpha,mask,re,im in rows}

def main():
    assert not OUT.exists()
    grade3,binary3 = read(G3)
    grade2,binary2 = read(G2)
    labels = [tuple(x) for x in grade3['labels']]
    columns = [column(rows) for rows in grade3['columns']]
    assert len(labels)==61 and len(columns)==61
    by_label = dict(zip(labels,columns))
    rhs = column(grade3['rhs'])
    bindings = [G3,binary3,G2,binary2,Path(__file__)]
    count2 = 0
    for label,rows in zip(grade2['labels'],grade2['columns']):
        key = tuple(label)
        if key[0]!=3: continue
        other = column(rows)
        assert not (by_label[key].keys() & other.keys())
        by_label[key].update(other)
        count2 += 1
    assert count2==27
    count4 = 0
    for path in BASE.glob('coupled_transverse_third_s2_selected_k4_*.json'):
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary)==receipt['payload_sha256']
        with gzip.open(binary,'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            key = (item['k'],item['branch'],item['copy'])
            other = column(row for row in item['rows']
                           if (row[2]&65535).bit_count()==4)
            assert not (by_label[key].keys() & other.keys())
            by_label[key].update(other)
            count4 += 1
        bindings.extend((path,binary))
    assert count4==34
    ranks = {}
    for prime in (65521,65537):
        ranks[str(prime)] = [sextic.rank_with_pivots(columns,prime)[0],
                             sextic.rank_with_pivots(columns+[rhs],prime)[0]]
        print(prime,ranks[str(prime)],flush=True)
    report = {'schema':'coupled-vector-320-s2-grade234-old-joint-v1',
              'passed':True,'old_source_columns':len(columns),
              'grade2_old_channels':count2,'grade4_old_channels':count4,
              'grade2_sampled_rows':len(grade2['rhs']),
              'grade3_sampled_rows':len(grade3['rhs']),
              'two_prime_image_augmented_ranks':ranks,
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in bindings},
              'boundary':'Joint sampled necessary test preserving zero grade-two sample and original grade-four selected rows while cancelling sampled grade-three spill. Vector channels, complete coordinates and other representatives remain open.'}
    if all(a==b for a,b in ranks.values()):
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
        report['exact_sample_residual_keys'] = bad
        report['exact_sample_passed'] = bad==0
        report['exact_terms'] = [[*labels[j],x.numerator,x.denominator]
                                 for j,x in zip(chosen,coefficients) if x]
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'ranks':ranks,
                      'exact_passed':report.get('exact_sample_passed'),
                      'terms':len(report.get('exact_terms',[]))}),flush=True)

if __name__=='__main__':
    main()
