#!/usr/bin/env python3
"""Exact tiny highest bases at radical grade zero for the final lift targets."""
import argparse
import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    columns_at_weight,SOURCE_TYPES,TARGET_TYPES)
from direct_splitting_fourform330_theta12_j8_family_swap_v1 import raising_residual
from direct_splitting_fourform330_d1_320_theta6_highest import sign
import p06_grade24_h3_type768_highest_gate as spin

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('degree',type=int,choices=(13,14))
    parser.add_argument('label')
    args=parser.parse_args();degree=args.degree;label=args.label
    types=TARGET_TYPES if degree==13 else SOURCE_TYPES
    assert label in types
    char=json.loads(CHAR.read_text())
    part='theta13_first_lift_target' if degree==13 else 'theta14_correction_source'
    assert char['radical_graded_counts'][part][0][label]==1
    columns=columns_at_weight(degree,0,types[label])
    equations=defaultdict(lambda:[0]*len(columns))
    for col,(_,active) in enumerate(columns):
        for root in range(4):
            for slot,old in enumerate(active):
                moved=spin.spin_raise(old,root)
                if moved is None:continue
                changed=active[:slot]+(moved,)+active[slot+1:]
                orientation=sign(changed)
                if orientation:
                    equations[root,tuple(sorted(changed))][col]+=orientation
    rows=[row for row in equations.values() if any(row)]
    pivots={}
    for row in rows:
        work={i:Fraction(value) for i,value in enumerate(row) if value}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]={i:value/factor for i,value in work.items()}
                break
            factor=work[lead]
            for i,value in old.items():
                result=work.get(i,0)-factor*value
                if result:work[i]=result
                else:work.pop(i,None)
    free=[i for i in range(len(columns)) if i not in pivots]
    assert len(free)==1
    vector=[Fraction(0)]*len(columns);vector[free[0]]=1
    for lead in sorted(pivots,reverse=True):
        vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items()
                          if i!=lead)
    denominator=math.lcm(*(x.denominator for x in vector))
    integers=[int(x*denominator) for x in vector]
    divisor=math.gcd(*integers)
    integers=[x//divisor for x in integers]
    if next(x for x in integers if x)<0:integers=[-x for x in integers]
    assert raising_residual(columns,integers)==0
    basis=[[[*radical],[*active],coefficient]
           for (radical,active),coefficient in zip(columns,integers) if coefficient]
    out=BASE/f'theta{degree}_first_lift_highest_k0_{label}_v1.json'
    report={'schema':'direct-splitting-fourform330-final-k0-highest-v1',
            'passed':True,'degree':degree,'radical_degree':0,'type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),
            'rank':len(pivots),'multiplicity':1,'basis':[basis],
            'support_sizes':[len(basis)],'exact_raising_residual':0,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (CHAR,Path(__file__))},
            'boundary':'Exact primitive one-dimensional abstract highest basis at radical grade zero. Physical pairing and source image remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'degree':degree,'type':label,
                      'weight_columns':len(columns),'rank':len(pivots)}))


if __name__=='__main__':main()
