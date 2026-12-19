#!/usr/bin/env python3
"""Complete four-channel grade10 h2 raw target rows with corrected height."""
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
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HEIGHT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
JETS=P06/'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
G14=P06/'actual-image-curvature-fourform-grade14-first-hook-common-jets.json'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-dual-target.json'
ROWS=((54817,26898),(6169,5739),(32389,28566),
      (46241,45673),(46241,27058),(32389,26886),
      (0,32771),(0,296),(0,2))


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    height,jets,g14=[json.loads(p.read_text()) for p in (HEIGHT,JETS,G14)]
    assert all(x['passed'] for x in (height,jets,g14))
    assert height['actual_h2_multiplicity']==4
    groups=defaultdict(list)
    for entry in jets['entries']:
        path=ROOT/entry['split_payload']
        assert sha(path)==entry['split_payload_sha256']
        groups[(12,2)].append((entry['name'],read(path,b'P06H10J1')))
    old=g14['entries'][0]
    assert old['name']=='q5-theta24-30010' and old['lowest_height']==0
    block=next(b for b in old['blocks'] if b['height']==0)
    assert block['N']==0 and block['s_order']==0
    path=ROOT/block['payload'];assert sha(path)==block['payload_sha256']
    groups[(8,0)].append(('q7-theta24-30010-s1',read(path,b'P06H14J1')))
    assert len(groups[(12,2)])==3 and len(groups[(8,0)])==1
    gb=fock.GAMMA.read_bytes();assert gb[:8]==b'SQPGATE1'
    gamma=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    opts=[]
    for j in range(32):
        choice=[(i,int(transpose[i,j])) for i in range(32) if transpose[i,j]]
        assert len(choice)==2 and choice[0][0]<16<=choice[1][0]
        opts.extend((*choice[0],*choice[1]))
    options=P06/'actual-image-curvature-fourform-grade10-h2-complete-dual-options.bin'
    options.write_bytes(struct.pack('<128i',*opts))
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
        right=right_q.right_charge_input(inp)
        values={};functional_support={}
        for (degree,radical),sources in groups.items():
            functional=defaultdict(int)
            for state,right_factor in right.items():
                for intermediate,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,intermediate,degree):
                        coefficient=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:functional[mask]+=right_factor*fhat_factor*coefficient
            functional={mask:value for mask,value in functional.items() if value}
            input_path=P06/f'actual-image-curvature-fourform-grade10-h2-four-dual-{inp}-{out}-d{degree}-input.bin'
            output_path=P06/f'actual-image-curvature-fourform-grade10-h2-four-dual-{inp}-{out}-d{degree}-n{radical}.bin'
            write(input_path,b'P06F14I1',functional)
            subprocess.run([str(EXE),str(input_path),str(options),str(output_path),str(radical)],check=True,capture_output=True)
            dual=read(output_path,b'P06F14O1');scale=1<<(degree//2)
            functional_support[f'd{degree}n{radical}']=[len(functional),len(dual)]
            for name,source in sources:
                numerator=sum(source.get(mask,0)*coefficient for mask,coefficient in dual.items())
                assert numerator%scale==0,(name,inp,out,numerator)
                values[name]=numerator//scale
        rows.append({'input':inp,'output':out,'source_values':values,
                     'functional_supports':functional_support,
                     'fhat_reverse_row':[list(x) for x in reverse[out]]})
        print(inp,out,values,flush=True)
    names=[name for sources in groups.values() for name,_ in sources]
    assert len(names)==4
    report={
        'schema':'p06-grade10-h2-complete-four-source-dual-target-v1','passed':True,
        'source_names':names,'rows':rows,
        'normalization':'Each source split jet is actual common A prime; transpose rotor pairing is divided by 2^(formal degree/2): 64 for q5 N2, 16 for s-dressed q7 N0.',
        'method':'Exact graded right-Q and full-PBW left-Fhat reverse rows, unit monomial functional, transpose exterior rotor restricted to source radical degree.',
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HEIGHT,JETS,G14,EXE,fock.GAMMA,fock.PBW,options)},
        'scope':'Complete four candidate h2 raw target rows after corrected source-height inventory. Ambient h1 correction and grade10 C_sigma kernel separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
