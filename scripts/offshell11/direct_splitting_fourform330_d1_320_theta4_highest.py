#!/usr/bin/env python3
"""Complete 30-copy Spin(9) highest inventory in Λ⁴(16+16)."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/theta4_highest.json'
TARGETS = {'36': (2,2,0,0), '84': (2,2,2,0), '126': (2,2,2,2)}
EXPECTED = {
    0: {'36':0,'84':0,'126':1},
    1: {'36':2,'84':2,'126':2},
    2: {'36':2,'84':3,'126':4},
    3: {'36':2,'84':2,'126':2},
    4: {'36':0,'84':0,'126':1},
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i]>items[j] for i in range(len(items))
                     for j in range(i+1,len(items))) & 1 else 1


def solve(k, label, target):
    columns = [(radical, active)
               for radical in itertools.combinations(range(16),k)
               for active in itertools.combinations(range(16),4-k)
               if tuple(sum(spin.sw(i)[a] for i in radical+active)
                        for a in range(4)) == target]
    rows = defaultdict(dict)
    for column,(radical,active) in enumerate(columns):
        for root in range(4):
            for factor,items in enumerate((radical,active)):
                for slot,old in enumerate(items):
                    moved=spin.spin_raise(old,root)
                    if moved is None:continue
                    changed=items[:slot]+(moved,)+items[slot+1:]
                    orientation=sign(changed)
                    if not orientation:continue
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (root,radical,tuple(sorted(changed)))
                    add(rows,key,column,orientation)
    rank,basis=exact_kernel(rows,len(columns))
    if len(basis)!=EXPECTED[k][label]:
        raise AssertionError(f'theta4 multiplicity {k,label,rank,len(basis)}')
    for vector in basis:
        if any(sum(value*vector[column] for column,value in row.items())
               for row in rows.values()):
            raise AssertionError('theta4 highest residual')
    return {'weight_columns':len(columns),'raising_rows':len(rows),
            'rank':rank,'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector) if coefficient]
                     for vector in basis]}


def main():
    modules={}
    for k in range(5):
        modules[str(k)]={label:solve(k,label,target)
                         for label,target in TARGETS.items()}
    result={'36':sum(modules[str(k)]['36']['multiplicity'] for k in range(5)),
            '84':sum(modules[str(k)]['84']['multiplicity'] for k in range(5)),
            '126':sum(modules[str(k)]['126']['multiplicity'] for k in range(5))}
    if result!={'36':6,'84':7,'126':10}:
        raise AssertionError('theta4 complete character count')
    report={'schema':'direct-splitting-fourform330-d1-320-theta4-highest-v1',
            'passed':True,'modules':modules,'multiplicities':result,
            'external_scalar_channel_count':result['36']+2*result['84']+result['126'],
            'boundary':'Complete abstract Spin9 highest basis for the 30 candidate quartic-theta corrections. Lowering, physical D-label variance, actual P320 derivative image and C_sigma are not yet computed.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'multiplicities':result,'scalar_channels':report['external_scalar_channel_count'],
                      'supports':{label:[len(v) for k in range(5)
                                          for v in modules[str(k)][label]['basis']]
                                  for label in TARGETS}}))


if __name__=='__main__':main()
