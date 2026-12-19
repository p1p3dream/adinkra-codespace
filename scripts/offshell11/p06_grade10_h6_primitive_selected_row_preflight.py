#!/usr/bin/env python3
"""One exact h6 raw target row on four primitive q3 theta16 sources."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT/'docs/11d-offshell-work/P06'
SOURCE = P06/'actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json'
INVENTORY = P06/'actual-image-curvature-fourform-grade10-h6-candidate-inventory.json'
EXE = ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT = P06/'actual-image-curvature-fourform-grade10-h6-primitive-one-row-preflight.json'
INPUT,OUTPUT = (int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)==3 else (54817,26898)
if len(sys.argv)==3:
    OUT = P06/f'actual-image-curvature-fourform-grade10-h6-primitive-row-{INPUT}-{OUTPUT}-preflight.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    source,inventory=[json.loads(p.read_text()) for p in (SOURCE,INVENTORY)]
    assert source['passed'] and inventory['passed'] and len(source['entries'])==4
    gb=fock.GAMMA.read_bytes();assert gb[:8]==b'SQPGATE1'
    gamma=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    opts=[]
    for j in range(32):
        choices=[(i,int(transpose[i,j])) for i in range(32) if transpose[i,j]]
        assert len(choices)==2 and choices[0][0]<16<=choices[1][0]
        opts.extend((*choices[0],*choices[1]))
    tag=f'-{INPUT}-{OUTPUT}' if len(sys.argv)==3 else ''
    options=P06/f'actual-image-curvature-fourform-grade10-h6-primitive-dual-options{tag}.bin'
    options.write_bytes(struct.pack('<128i',*opts))
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    reverse=[]
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            output_index=starts[index]+j
            if states[output_index]!=OUTPUT:continue
            raw=matrix[offsets[index]+j];assert raw%256==0
            factor=raw//256+(660 if output_index==index else 0)
            if factor:reverse.append((state,factor))
    assert reverse
    functional=defaultdict(int)
    right=right_q.right_charge_input(INPUT)
    for state,right_factor in right.items():
        for intermediate,fhat_factor in reverse:
            for mask in allowed_masks(state,intermediate,16):
                coefficient=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                if coefficient:functional[mask]+=right_factor*fhat_factor*coefficient
    functional={mask:value for mask,value in functional.items() if value}
    dual_input=P06/f'actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-input{tag}.bin'
    dual_output=P06/f'actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-n6{tag}.bin'
    write(dual_input,b'P06F14I1',functional)
    subprocess.run([str(EXE),str(dual_input),str(options),str(dual_output),'6'],check=True,capture_output=True)
    dual=read(dual_output,b'P06F14O1')
    results=[]
    for item in source['entries']:
        payload=ROOT/item['payload'];assert sha(payload)==item['payload_sha256']
        cuda=read(payload,b'P06PSGH1')
        positive=reconstruct(cuda,16,-1)
        assert len(positive)==len(cuda)
        for root in (2,1,0):positive=source_step(positive,root,False)
        formal=formal_from_theta(positive,16)
        numerator=sum(value*dual.get(mask,0) for mask,value in formal.items())
        assert numerator%256==0
        results.append({'name':item['name'],'lowered_positive_support':len(positive),
                        'formal_support':len(formal),'raw_target_value':numerator//256})
        print(item['name'],results[-1]['raw_target_value'],flush=True)
    report={'schema':'p06-grade10-h6-primitive-one-row-preflight-v1','passed':True,
            'input':INPUT,'output':OUTPUT,'right_charge_support':len(right),
            'fhat_reverse_row':reverse,'dual_formal_support':len(functional),
            'dual_split_support':len(dual),'entries':results,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
                            (SOURCE,INVENTORY,EXE,fock.GAMMA,fock.PBW,options,dual_input,dual_output)},
            'scope':'One raw right-Q to T to Fhat selected row on four primitive q3 theta16 sources. Three s-dressed h6 source columns, complete target rank and h5 ambient correction remain open. No selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),flush=True)


if __name__=='__main__':main()
