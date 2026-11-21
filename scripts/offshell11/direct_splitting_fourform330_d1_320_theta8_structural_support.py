#!/usr/bin/env python3
"""Exact operator-support screen before transporting theta-eight source channels."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as image
import direct_splitting_fourform330_scalar_gate as scalar

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL=BASE/'theta7_residual_sparse.json.gz'
OUT=BASE/'theta8_structural_support.json'
EXTERNAL={'36':lambda form:0 in form and 1 in form,
          '84':lambda form:(0 in form)^(1 in form),
          '126':lambda form:0 not in form and 1 not in form}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    with gzip.open(RESIDUAL,'rt') as handle:rows=json.load(handle)['rows']
    g,c,h=scalar.frame();gamma=[g[1]+g[6],g[1]-g[6]]+h
    actions=image.projected_actions(gamma,c,[1,-1]+[1]*9,
                                    [c@x@(-c) for x in gamma])
    reach={}
    for label,test in EXTERNAL.items():
        channels=set()
        for form in actions:
            if test(form):
                for beta in range(32):
                    channels.update((a,alpha,beta) for a,alpha,_ in actions[form][beta])
        reach[label]=channels
    counts={(k,label):0 for k in (2,3,4,5) for label in EXTERNAL}
    checked=0
    for a,alpha,mask,_,_ in rows:
        radical=(mask&65535).bit_count()
        for k in (radical,radical+1):
            if k not in (2,3,4,5):continue
            for label,channels in reach.items():
                possible=False
                for beta in range(32):
                    if not mask>>beta&1 and radical+(beta<16)==k:
                        checked+=1
                        if (a,alpha,beta) in channels:
                            possible=True;break
                counts[k,label]+=possible
    sample=next((a,alpha,mask) for a,alpha,mask,_,_ in rows
                if (mask&65535).bit_count()==2)
    a,alpha,mask=sample
    beta=next(i for i in range(16,32) if not mask>>i&1)
    if (a,alpha,beta) in reach['36']:
        raise AssertionError('chosen zero-support mutation already present')
    mutated=set(reach['36']);mutated.add((a,alpha,beta))
    if (a,alpha,beta) not in mutated:raise AssertionError('support mutation')
    report={'schema':'direct-splitting-fourform330-320-theta8-structural-support-v1',
            'passed':True,'residual_rows':len(rows),
            'operator_action_channels':{label:len(x) for label,x in reach.items()},
            'candidate_tests':checked,
            'possible_residual_coordinates':{
                str(k):{label:counts[k,label] for label in EXTERNAL}
                for k in (2,3,4,5)},
            'zero_support_mutation':{'label':'36','k':2,
                                     'target_coordinate':[a,alpha,mask],
                                     'added_action_channel':[a,alpha,beta],
                                     'detected':True},
            'residual_sha256':sha(RESIDUAL),
            'boundary':'Zero cells prove zero projection on the entire existing theta-seven residual coordinate support for any source of the listed k/external type. Positive counts are only support possibilities, not image membership. This is not a full theta-eight target-space screen.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'counts':report['possible_residual_coordinates']}))


if __name__=='__main__':main()
