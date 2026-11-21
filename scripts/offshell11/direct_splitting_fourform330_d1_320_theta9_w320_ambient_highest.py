#!/usr/bin/env python3
"""Small abstract ambient V11 tensor S32 highest-vector inventory for W320 target."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel,add

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta9_w320_ambient_highest.json'
TARGETS={'16':(1,1,1,1),'128':(3,1,1,1)}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    blocks={}
    for label,target in TARGETS.items():
        columns=[]
        for ext in range(11):
            vector_weight=(0,0,0,0) if ext<2 else spin.vw(ext-2)
            for half in range(2):
                for index in range(16):
                    weight=tuple(vector_weight[a]+spin.sw(index)[a] for a in range(4))
                    if weight==target:
                        columns.append((ext,half,index))
        rows=defaultdict(dict)
        for column,(ext,half,index) in enumerate(columns):
            for root in range(4):
                if ext>=2:
                    moved=spin.vector_raise(ext-2,root)
                    if moved is not None:
                        add(rows,(root,2+moved[0],half,index),column,moved[1])
                moved=spin.spin_raise(index,root)
                if moved is not None:
                    add(rows,(root,ext,half,moved),column,1)
        rank,basis=exact_kernel(rows,len(columns))
        expected=6 if label=='16' else 2
        if len(basis)!=expected:raise AssertionError((label,len(columns),rank,len(basis)))
        for vector in basis:
            if any(sum(coefficient*vector[column] for column,coefficient in row.items())
                   for row in rows.values()):raise AssertionError('raising residual')
        blocks[label]={'weight_columns':len(columns),'raising_rows':len(rows),
                       'rank':rank,'ambient_highest_multiplicity':expected,
                       'basis':[[[ext,half,index,coefficient]
                                 for (ext,half,index),coefficient in zip(columns,vector)
                                 if coefficient] for vector in basis]}
    report={'schema':'direct-splitting-fourform330-theta9-w320-ambient-highest-v1',
            'passed':True,'blocks':blocks,
            'gamma_trace_target_highest_multiplicities':{'16':2,'128':0},
            'expected_W320_highest_multiplicities':{'16':4,'128':2},
            'boundary':'Exact abstract V11 tensor S32 highest vectors before gamma trace. Dual spinor charge bridge, physical W320 projector and nondegenerate target pairing remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'ambient':{x:blocks[x]['ambient_highest_multiplicity'] for x in blocks}}))


if __name__=='__main__':main()
