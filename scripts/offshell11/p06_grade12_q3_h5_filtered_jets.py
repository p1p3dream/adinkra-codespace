#!/usr/bin/env python3
"""Common-parameter first h5 split jets for primitive grade12 q3 hooks."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade14_first_hook_common_jets import transform
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HOOK=P06/'actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json'
COPIES=P06/'actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json'
OPTIONS=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade12-q3-h5-filtered-jets.json'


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
    hook=json.loads(HOOK.read_text());copies=json.loads(COPIES.read_text())
    assert hook['passed'] and copies['passed']
    assert sha(OPTIONS)=='4cdcc8c6cfa0dc06279f2a8f5dd546c5395df4c34ff8f59c03b5b227be834b70'
    packed=struct.unpack('<128i',OPTIONS.read_bytes())
    opts={i:[(packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])] for i in range(32)}
    sources=[('q3-theta18-10010',reconstruct(read(ROOT/hook['payload'],b'P06PSGH1'),18,-1),hook['payload_sha256'])]
    for e in copies['entries']:
        sources.append((f"q3-theta18-20100-copy{e['copy']}",
                        read(ROOT/e['positive_D5'],b'P06G12L1'),e['positive_D5_sha256']))
    assert len(sources)==4
    entries=[]
    for name,source,source_hash in sources:
        for root in (2,1,0):source=source_step(source,root,False)
        assert source
        formal=formal_from_theta(source,18)
        assert formal and all(mask.bit_count()==14 for mask in formal)
        formal_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        write(formal_path,b'P06F14I1',formal)
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f'actual-image-curvature-fourform-grade12-{name}-h5-rotor-sample.bin'
        sample_out=P06/f'actual-image-curvature-fourform-grade12-{name}-h5-rotor-sample-out.bin'
        write(sample_path,b'P06F14I1',sample)
        subprocess.run([str(EXE),str(sample_path),str(OPTIONS),str(sample_out),'5'],
                       check=True,capture_output=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==5}
        assert read(sample_out,b'P06F14O1')==expected
        numerator_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h5-rotor-numerator.bin'
        run=subprocess.run([str(EXE),str(formal_path),str(OPTIONS),str(numerator_path),'5'],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b'P06F14O1')
        assert numerator and all((m&65535).bit_count()==5 and m.bit_count()==14 for m in numerator)
        assert all(v%2==0 for v in numerator.values())
        actual={m:v//2 for m,v in numerator.items()}
        payload=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h5-split.bin'
        write(payload,b'P06H12J5',actual)
        q=3;d=14;N=5
        exponent=q-1+N-d//2
        assert exponent==0
        entries.append({'name':name,'theta_degree':18,'formal_degree':d,
                        'momentum_degree':q,'radical_degree':N,'s_order':0,'height':5,
                        'source_sha256':source_hash,'positive_D5_lowered_support':len(source),
                        'formal_support':len(formal),'split_h5_support':len(actual),
                        'split_h5_gcd':math.gcd(*actual.values()),
                        'sample_output_sha256':sha(sample_out),'rotor_run':run.stdout.strip(),
                        'split_payload':str(payload.relative_to(ROOT)),
                        'split_payload_sha256':sha(payload)})
        print(name,len(formal),len(actual),flush=True)
    report={'schema':'p06-grade12-q3-h5-filtered-jets-v1','passed':True,
            'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
            'normalization':'Primitive q3 N5 inverse rotor numerator divided by 2 for A prime; integer rotor scale 2^7=128.',
            'entries':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HOOK,COPIES,OPTIONS,EXE)},
            'scope':'Four primitive q3 first h5 split jets only. Later q5/q7 first h5 source jets and complete N4 plus sN2 plus s2N0 correction remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
