#!/usr/bin/env python3
"""Second grade12 q4 common-parameter jets at h7, radical degree five."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade14_first_hook_common_jets import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
H3=P06/'actual-image-curvature-fourform-grade12-h3-hook-filtered-jets.json'
OPTIONS=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade12-q4-h7-filtered-jets.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path:Path,magic:bytes)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==magic
    n=struct.unpack_from('<I',b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from('<Iq',b,12+12*i) for i in range(n))


def write(path:Path,magic:bytes,state:dict[int,int])->None:
    path.write_bytes(magic+struct.pack('<I',len(state))+
                     b''.join(struct.pack('<Iq',m,v) for m,v in sorted(state.items())))


def main()->None:
    h3=json.loads(H3.read_text());assert h3['passed']
    assert sha(OPTIONS)=='4cdcc8c6cfa0dc06279f2a8f5dd546c5395df4c34ff8f59c03b5b227be834b70'
    packed=struct.unpack('<128i',OPTIONS.read_bytes())
    opts={i:[(packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])] for i in range(32)}
    entries=[]
    for e in h3['entries']:
        if e.get('momentum_degree')!=4:continue
        name=e['name']
        formal=P06/f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        state=read(formal,b'P06F14I1')
        assert len(state)==e['formal_support'] and all(m.bit_count()==12 for m in state)
        sample=dict(list(sorted(state.items()))[:8])
        sample_path=P06/f'actual-image-curvature-fourform-grade12-{name}-h7-rotor-sample.bin'
        sample_out=P06/f'actual-image-curvature-fourform-grade12-{name}-h7-rotor-sample-out.bin'
        write(sample_path,b'P06F14I1',sample)
        subprocess.run([str(EXE),str(sample_path),str(OPTIONS),str(sample_out),'5'],
                       check=True,capture_output=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==5}
        assert read(sample_out,b'P06F14O1')==expected
        numerator_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h7-rotor-numerator.bin'
        run=subprocess.run([str(EXE),str(formal),str(OPTIONS),str(numerator_path),'5'],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b'P06F14O1')
        assert numerator and all((m&65535).bit_count()==5 and m.bit_count()==12 for m in numerator)
        assert all(v%2==0 for v in numerator.values())
        actual={m:v//2 for m,v in numerator.items()}
        payload=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h7-split.bin'
        write(payload,b'P06H12J7',actual)
        q=4;d=12;N=5
        exponent=q-1+N-d//2
        assert exponent==2
        entries.append({'name':name,'theta_degree':20,'formal_degree':12,
                        'momentum_degree':4,'radical_degree':5,'s_order':1,'height':7,
                        'formal_sha256':sha(formal),'split_h7_support':len(actual),
                        'split_h7_gcd':math.gcd(*actual.values()),
                        'rotor_run':run.stdout.strip(),'sample_output_sha256':sha(sample_out),
                        'split_payload':str(payload.relative_to(ROOT)),
                        'split_payload_sha256':sha(payload)})
        print(name,len(state),len(actual),flush=True)
    assert len(entries)==4
    report={'schema':'p06-grade12-q4-h7-filtered-jets-v1','passed':True,
            'common_parameter':h3['common_parameter'],
            'entries':entries,'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (H3,OPTIONS,EXE)},
            'scope':'Second q4 common-parameter source blocks at h7, N5 and intrinsic s-order1. No first-h7 q2/geometric channels, target or correction inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
