#!/usr/bin/env python3
"""Two correction-clean grade12 h7 targets with split and formal-dual sources."""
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
MANIFEST=P06/'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json'
ROWS=((54817,26898),(27031,5739))


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def options_from_matrix(matrix:np.ndarray)->bytes:
    choices=[]
    for old in range(32):
        opts=[(new,int(matrix[new,old])) for new in range(32) if matrix[new,old]]
        assert len(opts)==2 and opts[0][0]<16<=opts[1][0]
        choices.extend((*opts[0],*opts[1]))
    return struct.pack('<128i',*choices)


def main()->None:
    manifest=json.loads(MANIFEST.read_text());assert manifest['passed'] and len(manifest['entries'])==12
    blob=fock.GAMMA.read_bytes();assert blob[:8]==b'SQPGATE1'
    gamma=np.frombuffer(blob,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    generator=gamma[0]@(gamma[1]+gamma[6])
    forward=np.eye(32,dtype=np.int64)+generator
    inverse=np.eye(32,dtype=np.int64)-generator
    assert np.array_equal(forward@inverse,2*np.eye(32,dtype=np.int64))
    dual_options=P06/'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
    inverse_options=P06/'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
    dual_options.write_bytes(options_from_matrix(forward.T))
    inverse_options.write_bytes(options_from_matrix(inverse.T))
    groups=defaultdict(list)
    for e in manifest['entries']:
        p=ROOT/e['payload'];assert sha(p)==e['payload_sha256']
        groups[(e['formal_degree'],e['radical_degree'])].append((e,read(p,e['payload_magic'].encode())))
    assert set(groups)=={(16,7),(12,5),(8,3),(4,1)}
    pbw=fock.load_pbw();states,starts,sizes,offsets,matrix=pbw
    wanted={out for _,out in ROWS};reverse={out:[] for out in wanted}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            output_index=starts[index]+j;out=states[output_index]
            if out not in wanted:continue
            raw=matrix[offsets[index]+j];assert raw%256==0
            factor=raw//256+(660 if output_index==index else 0)
            if factor:reverse[out].append((state,factor))
    for row in reverse.values():row.sort()
    output_rows=[]
    for inp,out in ROWS:
        values={};counts={};right=right_q.right_charge_input(inp)
        for (degree,radial),sources in sorted(groups.items(),reverse=True):
            functional=defaultdict(int)
            for state,right_factor in right.items():
                for intermediate,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,intermediate,degree):
                        coefficient=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:functional[mask]+=right_factor*fhat_factor*coefficient
            functional={m:v for m,v in functional.items() if v}
            input_path=P06/f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d{degree}-input.bin'
            first_path=P06/f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d{degree}-n{radial}.bin'
            write(input_path,b'P06F14I1',functional)
            run=subprocess.run([str(EXE),str(input_path),str(dual_options),str(first_path),str(radial)],
                               check=True,capture_output=True,text=True)
            first=read(first_path,b'P06F14O1')
            counts[f'd{degree}n{radial}']={'unit_functional_support':len(functional),
                                         'first_dual_support':len(first),
                                         'first_rotor_run':run.stdout.strip()}
            formal_sources=[(e,source) for e,source in sources if e['mode']=='formal_dual']
            formal_dual={}
            if formal_sources:
                second_input=P06/f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d{degree}-second-input.bin'
                second_path=P06/f'actual-image-curvature-fourform-grade12-h7-dual-{inp}-d{degree}-formal.bin'
                write(second_input,b'P06F14I1',first)
                second_run=subprocess.run([str(EXE),str(second_input),str(inverse_options),str(second_path),'-1'],
                                          check=True,capture_output=True,text=True)
                formal_dual=read(second_path,b'P06F14O1')
                counts[f'd{degree}n{radial}']['formal_dual_support']=len(formal_dual)
                counts[f'd{degree}n{radial}']['second_rotor_run']=second_run.stdout.strip()
            for e,source in sources:
                if e['mode']=='split':
                    numerator=sum(v*first.get(m,0) for m,v in source.items())
                    scale=1<<(degree//2)
                else:
                    numerator=sum(v*formal_dual.get(m,0) for m,v in source.items())
                    scale=2*(1<<(degree//2))
                assert numerator%scale==0,(e['name'],inp,out,numerator,scale)
                values[e['name']]=numerator//scale
        output_rows.append({'input':inp,'output':out,'source_values':values,
                            'functional_counts':counts,
                            'fhat_reverse_row':[list(x) for x in reverse[out]],
                            'right_charge_support':len(right)})
        print(inp,out,values,flush=True)
    report={'schema':'p06-grade12-h7-twelve-source-dual-target-preflight-v1','passed':True,
            'rows':output_rows,'source_names':[e['name'] for e in manifest['entries']],
            'method':'Right-Q then exact PBW reverse left-Fhat row. First transpose forward Spin rotor projected to radical degree N. Split sources pair directly with /2^(d/2); two formal-only q2 sources use a second inverse-transpose rotor and /[2*2^(d/2)], bypassing giant forward split jets.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                            for p in (MANIFEST,EXE,fock.GAMMA,fock.PBW,dual_options,inverse_options)},
            'scope':'Two selected raw h7 target rows on twelve source coordinates. Complete post-h5 source-kernel projection and ambient h6 correction are separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
