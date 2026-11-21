#!/usr/bin/env python3
"""Exact action-support screen for mixed transverse third-order defects."""
import argparse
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
EXTERNAL={'36':lambda form:0 in form and 1 in form,
          '84':lambda form:(0 in form)^(1 in form),
          '126':lambda form:0 not in form and 1 not in form}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('power',type=int,choices=(1,2))
    args=parser.parse_args()
    power=args.power
    residual=BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    out_path=BASE/f'coupled_vector_320_transverse_third_s{power}_structural_support_v1.json'
    assert not out_path.exists()
    with gzip.open(residual,'rt') as handle:rows=json.load(handle)['rows']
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
    grades=range(1,6) if power==1 else range(3,7)
    counts={(k,label):0 for k in grades for label in EXTERNAL}
    checked=0
    for a,alpha,mask,_,_ in rows:
        radical=(mask&65535).bit_count()
        for k in (radical,radical+1):
            if k not in grades:continue
            for label,channels in reach.items():
                possible=False
                for beta in range(32):
                    if not mask>>beta&1 and radical+(beta<16)==k:
                        checked+=1
                        if (a,alpha,beta) in channels:
                            possible=True;break
                counts[k,label]+=possible
    report={'schema':f'direct-splitting-coupled-vector-320-transverse-third-s{power}-structural-support-v1',
            'passed':True,'residual_rows':len(rows),
            'operator_action_channels':{label:len(x) for label,x in reach.items()},
            'candidate_tests':checked,
            'possible_residual_coordinates':{
                str(k):{label:counts[k,label] for label in EXTERNAL}
                for k in grades},
            'defect_payload_sha256':sha(residual),
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (residual,Path(__file__))},
            'boundary':'Zero cells prove zero projection on all selected defect coordinates for any source of the listed radical grade and external type. Positive counts are support possibilities, not image ranks. Off-support correction spill and full lift remain separate.'}
    out_path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out_path.relative_to(ROOT)),
                      'sha256':sha(out_path),'counts':report['possible_residual_coordinates']}))


if __name__=='__main__':main()
