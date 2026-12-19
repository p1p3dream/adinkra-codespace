#!/usr/bin/env python3
"""Exact weight-space size gate for theta-ten correction Clebsch blocks."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as character

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRE = BASE / 'theta10_lift_preflight.json'
OUT = BASE / 'theta10_highest_size_preflight.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight_counts():
    weights = list(itertools.product((-1, 1), repeat=4))
    table = [defaultdict(int) for _ in range(11)]
    table[0][(0, 0, 0, 0)] = 1
    for weight in weights:
        for degree in range(10, 0, -1):
            for old, count in list(table[degree-1].items()):
                target = tuple(old[i]+weight[i] for i in range(4))
                table[degree][target] += count
    return table


def coefficient(a, b, target):
    total = 0
    for weight, left in a.items():
        right = tuple(target[i]-weight[i] for i in range(4))
        total += left*b.get(right, 0)
    return total


def main():
    pre = json.loads(PRE.read_text())
    if not pre['passed']:
        raise AssertionError('character preflight')
    table = weight_counts()
    roots = [(2,-2,0,0),(0,2,-2,0),(0,0,2,-2),(0,0,0,2)]
    blocks = []
    for k in range(3, 7):
        for label in ('36','84','126'):
            target = character.TARGETS[label]
            columns = coefficient(table[k],table[10-k],target)
            adjacent = [coefficient(table[k],table[10-k],
                                    tuple(target[i]+root[i] for i in range(4)))
                        for root in roots]
            multiplicity = pre['theta10_source_by_radical_degree'][k][label]
            if columns < multiplicity:
                raise AssertionError('weight/irreducible count')
            blocks.append({'k':k,'type':label,'weight_columns':columns,
                           'adjacent_weight_rows_per_simple_root':adjacent,
                           'maximum_raising_rows':sum(adjacent),
                           'expected_highest_multiplicity':multiplicity,
                           'max_sparse_nonzeros_per_column':40,
                           'maximum_sparse_edges':columns*40})
    target_blocks = []
    for j in (3,4,5):
        for label,target in (('16',(1,1,1,1)),('128',(3,1,1,1))):
            target_blocks.append({'j':j,'type':label,
                                  'highest_weight_columns':coefficient(
                                      table[j],table[9-j],target),
                                  'highest_multiplicity':pre['theta9_target_by_radical_degree'][j][label]})
    report = {
        'schema':'direct-splitting-fourform330-320-theta10-highest-size-v1',
        'passed':True,'blocks':blocks,
        'necessary_target_highest_weight_blocks':target_blocks,
        'total_distinct_type_highest_channels':sum(x['expected_highest_multiplicity'] for x in blocks),
        'total_physical_highest_channels':sum(x['expected_highest_multiplicity']*(2 if x['type']=='84' else 1) for x in blocks),
        'largest_weight_columns':max(x['weight_columns'] for x in blocks),
        'largest_raising_rows_upper_bound':max(x['maximum_raising_rows'] for x in blocks),
        'largest_sparse_edges_upper_bound':max(x['maximum_sparse_edges'] for x in blocks),
        'largest_target_highest_weight_columns':max(x['highest_weight_columns'] for x in target_blocks),
        'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
        'boundary':'Exact character and weight-space size gate only. Adjacent weight dimensions upper-bound nonzero raising rows. No highest kernels, physical transport, theta-ten projected image or lift have been computed.'
    }
    if report['total_physical_highest_channels'] != 444:
        raise AssertionError('physical channel total')
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'largest_columns':report['largest_weight_columns'],
                      'largest_rows':report['largest_raising_rows_upper_bound'],
                      'largest_edges':report['largest_sparse_edges_upper_bound']}))


if __name__=='__main__':
    main()
