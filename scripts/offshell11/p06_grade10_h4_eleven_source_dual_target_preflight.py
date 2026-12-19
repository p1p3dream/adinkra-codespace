#!/usr/bin/env python3
"""Selected complete eleven-source grade10 h4 raw target rows."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks,read,write

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCES=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json'
ROWS=((54817,26898),(5864,27070),(27031,5739),
      (6169,5739),(46241,27058))


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    source=json.loads(SOURCES.read_text());assert source['passed'] and len(source['entries'])==11
    groups=defaultdict(list)
    for entry in source['entries']:
        path=ROOT/entry['split_payload'];assert sha(path)==entry['split_payload_sha256']
        magic=(b'P06H10J1' if entry['theta_degree']==18 else
               b'P06H14J1' if entry['theta_degree']==22 else b'P06H18J1')
        groups[(entry['formal_degree'],entry['radical_degree'])].append(
            (entry['name'],read(path,magic)))
    assert {key:len(value) for key,value in groups.items()}=={(14,4):6,(10,2):4,(6,0):1}
    gb=fock.GAMMA.read_bytes();assert gb[:8]==b'SQPGATE1'
    gamma=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    options=[]
    for j in range(32):
        choices=[(i,int(transpose[i,j])) for i in range(32) if transpose[i,j]]
        assert len(choices)==2 and choices[0][0]<16<=choices[1][0]
        options.extend((*choices[0],*choices[1]))
    options_path=P06/'actual-image-curvature-fourform-grade10-h4-dual-options.bin'
    options_path.write_bytes(struct.pack('<128i',*options))
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    wanted={out for _,out in ROWS};reverse={out:[] for out in wanted}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            out_index=starts[index]+j;out=states[out_index]
            if out not in wanted:continue
            raw=matrix[offsets[index]+j];assert raw%256==0
            factor=raw//256+(660 if out_index==index else 0)
            if factor:reverse[out].append((state,factor))
    rows=[]
    for inp,out in ROWS:
        right=right_q.right_charge_input(inp);values={};supports={}
        for (degree,radical),items in groups.items():
            functional=defaultdict(int)
            for state,right_factor in right.items():
                for intermediate,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,intermediate,degree):
                        coefficient=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:functional[mask]+=right_factor*fhat_factor*coefficient
            functional={mask:value for mask,value in functional.items() if value}
            source_path=P06/f'actual-image-curvature-fourform-grade10-h4-dual-{inp}-{out}-d{degree}-input.bin'
            dual_path=P06/f'actual-image-curvature-fourform-grade10-h4-dual-{inp}-{out}-d{degree}-n{radical}.bin'
            write(source_path,b'P06F14I1',functional)
            subprocess.run([str(EXE),str(source_path),str(options_path),str(dual_path),str(radical)],check=True,capture_output=True)
            dual=read(dual_path,b'P06F14O1');scale=1<<(degree//2)
            supports[f'd{degree}n{radical}']=[len(functional),len(dual)]
            for name,source_state in items:
                numerator=sum(source_state.get(mask,0)*coefficient for mask,coefficient in dual.items())
                assert numerator%scale==0,(name,inp,out,numerator,scale)
                values[name]=numerator//scale
        rows.append({'input':inp,'output':out,'source_values':values,
                     'functional_supports':supports,
                     'fhat_reverse_row':[list(x) for x in reverse[out]]})
        print(inp,out,values,flush=True)
    report={'schema':'p06-grade10-h4-eleven-source-dual-target-preflight-v1','passed':True,
            'source_names':[e['name'] for e in source['entries']],
            'rows':rows,
            'method':'Exact graded right-Q, full-PBW Fhat reverse row, unit monomial functional and transpose exterior rotor at N4/N2/N0, each divided by 2^(formal degree/2).',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
                (SOURCES,EXE,fock.GAMMA,fock.PBW,options_path)},
            'scope':'Selected raw h4 target matrix on all eleven actual first-height source channels. Ambient h3 correction and complete grade10 C_sigma kernel remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
