#!/usr/bin/env python3
"""Common-parameter first h1 split jets for three grade12 q5 hooks."""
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
Q5=P06/'actual-image-curvature-fourform-grade12-q5-theta22-30010-copies.json'
HIGH=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal.json'
HIGH_AUDIT=P06/'actual-image-curvature-fourform-grade12-q5-theta22-40100-independent-audit.json'
OPTIONS=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade12-q5-h1-filtered-jets.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path:Path,magic:bytes)->dict[int,int]:
    blob=path.read_bytes();assert blob[:8]==magic
    n=struct.unpack_from('<I',blob,8)[0];assert len(blob)==12+12*n
    return dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))


def write(path:Path,magic:bytes,state:dict[int,int])->None:
    path.write_bytes(magic+struct.pack('<I',len(state))+
                     b''.join(struct.pack('<Iq',m,v) for m,v in sorted(state.items())))


def main()->None:
    q5=json.loads(Q5.read_text());high=json.loads(HIGH.read_text())
    audit=json.loads(HIGH_AUDIT.read_text())
    assert all(x['passed'] for x in (q5,high,audit))
    assert audit['input_sha256'][str(HIGH.relative_to(ROOT))]==sha(HIGH)
    assert sha(OPTIONS)=='4cdcc8c6cfa0dc06279f2a8f5dd546c5395df4c34ff8f59c03b5b227be834b70'
    import struct as st
    packed=st.unpack('<128i',OPTIONS.read_bytes())
    opts={i:[(packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])] for i in range(32)}
    sources=[]
    for entry in q5['entries']:
        sources.append((f"q5-theta22-30010-copy{entry['copy']}",read(ROOT/entry['positive_D5'],b'P06G12L1'),entry['positive_D5_sha256']))
    positive=reconstruct(read(ROOT/high['payload'],b'P06PSGH1'),22,-1)
    sources.append(('q5-theta22-40100',positive,high['payload_sha256']))
    assert len(sources)==3
    entries=[]
    for name,source,source_hash in sources:
        for root in (2,1,0):source=source_step(source,root,False)
        assert source
        formal=formal_from_theta(source,22)
        assert formal and all(mask.bit_count()==10 for mask in formal)
        formal_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        write(formal_path,b'P06F14I1',formal)
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f'actual-image-curvature-fourform-grade12-{name}-h1-rotor-sample.bin'
        sample_out=P06/f'actual-image-curvature-fourform-grade12-{name}-h1-rotor-sample-out.bin'
        write(sample_path,b'P06F14I1',sample)
        subprocess.run([str(EXE),str(sample_path),str(OPTIONS),str(sample_out),'1'],
                       check=True,capture_output=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==1}
        assert read(sample_out,b'P06F14O1')==expected
        numerator_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h1-rotor-numerator.bin'
        run=subprocess.run([str(EXE),str(formal_path),str(OPTIONS),str(numerator_path),'1'],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b'P06F14O1')
        assert numerator and all((m&65535).bit_count()==1 and m.bit_count()==10 for m in numerator)
        assert all(v%2==0 for v in numerator.values())
        actual={m:v//2 for m,v in numerator.items()}
        payload=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h1-split.bin'
        write(payload,b'P06H12J1',actual)
        q=5;d=10;N=1
        exponent=q-1+N-d//2
        assert exponent==0
        entries.append({'name':name,'theta_degree':22,'formal_degree':d,
                        'momentum_degree':q,'radical_degree':N,
                        's_order':0,'height':1,'source_sha256':source_hash,
                        'positive_D5_lowered_support':len(source),
                        'formal_support':len(formal),'split_h1_support':len(actual),
                        'split_h1_gcd':math.gcd(*actual.values()),
                        'first_cell':list(min(actual.items())),
                        'sample_output_sha256':sha(sample_out),
                        'rotor_run':run.stdout.strip(),
                        'formal_sha256':sha(formal_path),
                        'numerator_sha256':sha(numerator_path),
                        'split_payload':str(payload.relative_to(ROOT)),
                        'split_payload_sha256':sha(payload)})
        print(name,len(formal),len(actual),flush=True)
    receipt={'schema':'p06-grade12-q5-h1-filtered-jets-v1','passed':True,
             'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
             'actual_source_normalization':'Each split numerator is divided by 2 for the common regular parameter. Integer inverse rotor scale is 2^(10/2)=32.',
             'entries':entries,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Q5,HIGH,HIGH_AUDIT,OPTIONS,EXE)},
             'scope':'Exact first h1 N1 common-parameter jets for three grade12 q5 high hooks, with eight-mask Python/C++ rotor canaries each. No Fhat target rank, correction or selector inference.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
