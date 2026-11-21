#!/usr/bin/env python3
"""Recompute radical-zero L330 scalar from physical 19-term binary source."""
import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_image as image

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
GROUPS=[BASE/f'theta10_19term_physical_k{k}_{branch}.bin'
        for k,branch in ((0,'84p'),(1,'36'),(1,'126'),(2,'84n'))]
TARGET=BASE/'theta10_leading_scalar_target_j0.json'
CANDIDATE=BASE/'theta10_full_symbol_rank.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    targets=[json.loads(TARGET.read_text())['coordinate_mask']]
    expected=[4*23950080]
    if json.loads(CANDIDATE.read_text())['scalar_normalized_kernel_witness']['scalar_value']!=[1,1]:
        raise AssertionError('candidate normalization')
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    bilinear=[jet.matrices(gamma,c,metric,form)[0]
              for form in itertools.combinations(range(11),4)]
    values=[[0,0] for _ in targets]
    hits=0;first=None;records=0
    for path in GROUPS:
        with path.open('rb') as handle:
            if handle.read(8)!=b'TH10PHY1':raise AssertionError('source magic')
            n=struct.unpack('<Q',handle.read(8))[0]
            raw=handle.read()
            if len(raw)!=16*n:raise AssertionError('source length')
            records+=n
        for form,mask,re,im in struct.iter_unpack('<IIii',raw):
            for i,target in enumerate(targets):
                if mask&target!=target:continue
                extra=mask^target
                if extra.bit_count()!=2:continue
                first_bit=(extra&-extra).bit_length()-1
                second_bit=(extra^(1<<first_bit)).bit_length()-1
                sign=-1 if ((mask&((1<<first_bit)-1)).bit_count()+
                            (mask&((1<<second_bit)-1)).bit_count()-1)&1 else 1
                coefficient=image.gaussian(bilinear[form][first_bit,second_bit])
                ar,ai=coefficient
                vr=sign*(re*ar-im*ai);vi=sign*(re*ai+im*ar)
                values[i][0]+=vr;values[i][1]+=vi
                hits+=1
                if first is None and (vr or vi):
                    first={'form':form,'mask':mask,'target_index':i,
                           'source_coefficient':[re,im],
                           'contribution':[vr,vi],
                           'mutation_delta_if_real_plus_one':[sign*ar,sign*ai]}
    if values!=[[x,0] for x in expected]:
        raise AssertionError(('scalar mismatch',values,expected))
    if first is None or first['mutation_delta_if_real_plus_one']==[0,0]:
        raise AssertionError('weak mutation')
    out=BASE/'theta10_19term_full_scalar_check.json'
    report={'schema':'direct-splitting-fourform330-320-theta10-19term-full-scalar-check-v1',
            'passed':True,'physical_records':records,'action_hits':hits,
            'coordinate_masks':targets,'scalar_coordinates':values,
            'first_contributing_record_mutation':first,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (*GROUPS,TARGET,CANDIDATE)},
            'boundary':'Exact radical-zero L330 contraction from all four '
                       'physical source groups at p=0. The one-coordinate '
                       'target sector completeness is bound separately by Spin9 '
                       'character and target-basis receipts. No momentum '
                       'lift, C_sigma or Fhat conclusion.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'values':values,'hits':hits,'records':records}))


if __name__=='__main__':main()
