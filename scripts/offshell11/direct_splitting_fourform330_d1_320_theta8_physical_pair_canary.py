#!/usr/bin/env python3
"""Exact Hodge-pairing canary for one full-j2 target coordinate."""
import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta8_leading_28term_physical_k3_84p.bin'
INVALID=BASE/'theta8_leading_28term_physical_k3_84p_unpaired_invalid.bin'
ACTION=BASE/'theta8_leading_projected_actions.bin'
TARGET=(0,16,20715520)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def actions():
    raw=ACTION.read_bytes()
    if raw[:8]!=b'TH8ACT01' or struct.unpack_from('<III',raw,8)!=(330,32,11):
        raise AssertionError('action ABI')
    return raw


def one(path,table):
    raw=path.read_bytes()
    if raw[:8]!=b'TH8PHY01':raise AssertionError('physical ABI')
    n=struct.unpack_from('<Q',raw,8)[0]
    if len(raw)!=16+16*n:raise AssertionError('physical length')
    a,alpha,target=TARGET
    candidate_masks={target|(1<<beta):beta for beta in range(16)
                     if not (target>>beta)&1}
    out=[0,0];hits=0;first_mutation=None
    for form,mask,re,im in struct.iter_unpack('<IIii',memoryview(raw)[16:]):
        beta=candidate_masks.get(mask)
        if beta is None:continue
        sign=-1 if (mask&((1<<beta)-1)).bit_count()&1 else 1
        offset=20+((form*32+beta)*11)*4
        for j in range(11):
            aa,bb,ar,ai=struct.unpack_from('<BBbb',table,offset+4*j)
            if aa==a and bb==alpha:
                out[0]+=sign*(re*ar-im*ai)
                out[1]+=sign*(re*ai+im*ar)
                hits+=1
                if first_mutation is None:
                    first_mutation={'source_form':form,'source_mask':mask,
                                    'source_coefficient':[re,im],
                                    'beta':beta,'delta_if_real_plus_one':
                                    [sign*ar,sign*ai]}
    return {'physical_records':n,'action_hits':hits,'coordinate':out,
            'first_matching_record_mutation':first_mutation}


def main():
    table=actions()
    correct=one(SOURCE,table)
    wrong=one(INVALID,table)
    if correct['coordinate']!=[0,0] or wrong['coordinate']!=[-304128,0]:
        raise AssertionError(('pairing canary',correct,wrong))
    if correct['first_matching_record_mutation']['delta_if_real_plus_one']==[0,0]:
        raise AssertionError('weak mutation')
    out=BASE/'theta8_leading_28term_physical_pair_canary.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-physical-pair-canary-v1',
            'passed':True,'target':list(TARGET),'paired':correct,
            'deliberately_unpaired_invalid':wrong,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (SOURCE,INVALID,ACTION)},
            'boundary':'One exact target coordinate and a single-record '
                       'mutation delta. Full P320 symbol reduction separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'paired':correct,'invalid':wrong}))


if __name__=='__main__':main()
