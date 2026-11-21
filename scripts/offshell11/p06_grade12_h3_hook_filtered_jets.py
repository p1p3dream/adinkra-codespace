#!/usr/bin/env python3
"""Common-parameter first h3 jets for grade12 q4 and s-dressed q6 hooks."""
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
Q4=P06/'actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json'
Q4_HIGH=P06/'actual-image-curvature-fourform-grade12-q4-theta20-30100-aux-source.json'
Q4_AUDIT=P06/'actual-image-curvature-fourform-grade12-q4-theta20-20010-independent-audit.json'
G16=P06/'actual-image-curvature-fourform-grade16-aux-hook-common-jets.json'
REUSE=P06/'actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json'
OPTIONS=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade12-h3-hook-filtered-jets.json'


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
    q4=json.loads(Q4.read_text());high=json.loads(Q4_HIGH.read_text())
    audit=json.loads(Q4_AUDIT.read_text());g16=json.loads(G16.read_text())
    reuse=json.loads(REUSE.read_text())
    assert all(x['passed'] for x in (q4,high,audit,g16,reuse))
    assert sha(OPTIONS)=='4cdcc8c6cfa0dc06279f2a8f5dd546c5395df4c34ff8f59c03b5b227be834b70'
    packed=struct.unpack('<128i',OPTIONS.read_bytes())
    opts={i:[(packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])] for i in range(32)}
    sources=[]
    for entry in q4['entries']:
        if not entry['emitted']:continue
        sources.append((f"q4-theta20-20010-copy{entry['copy']}",
                        read(ROOT/entry['positive_D5'],b'P06G12L1'),entry['positive_D5_sha256']))
    positive=reconstruct(read(ROOT/high['payload'],b'P06PSGH1'),20,-1)
    sources.append(('q4-theta20-30100',positive,high['payload_sha256']))
    assert len(sources)==4
    entries=[]
    for name,source,source_hash in sources:
        for root in (2,1,0):source=source_step(source,root,False)
        assert source
        formal=formal_from_theta(source,20)
        assert formal and all(mask.bit_count()==12 for mask in formal)
        formal_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        write(formal_path,b'P06F14I1',formal)
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f'actual-image-curvature-fourform-grade12-{name}-h3-rotor-sample.bin'
        sample_out=P06/f'actual-image-curvature-fourform-grade12-{name}-h3-rotor-sample-out.bin'
        write(sample_path,b'P06F14I1',sample)
        subprocess.run([str(EXE),str(sample_path),str(OPTIONS),str(sample_out),'3'],
                       check=True,capture_output=True)
        expected={m:v for m,v in transform(sample,opts).items() if (m&65535).bit_count()==3}
        assert read(sample_out,b'P06F14O1')==expected
        numerator_path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h3-rotor-numerator.bin'
        run=subprocess.run([str(EXE),str(formal_path),str(OPTIONS),str(numerator_path),'3'],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b'P06F14O1')
        assert numerator and all((m&65535).bit_count()==3 and m.bit_count()==12 for m in numerator)
        assert all(v%2==0 for v in numerator.values())
        actual={m:v//2 for m,v in numerator.items()}
        payload=P06/f'actual-image-curvature-fourform-grade12-{name}-common-h3-split.bin'
        write(payload,b'P06H12J3',actual)
        q=4;d=12;N=3
        exponent=q-1+N-d//2
        assert exponent==0
        entries.append({'name':name,'theta_degree':20,'formal_degree':d,
                        'momentum_degree':q,'radical_degree':N,
                        's_order':0,'height':3,'source_sha256':source_hash,
                        'positive_D5_lowered_support':len(source),
                        'formal_support':len(formal),'split_h3_support':len(actual),
                        'split_h3_gcd':math.gcd(*actual.values()),
                        'first_cell':list(min(actual.items())),
                        'sample_output_sha256':sha(sample_out),
                        'rotor_run':run.stdout.strip(),
                        'split_payload':str(payload.relative_to(ROOT)),
                        'split_payload_sha256':sha(payload)})
        print(name,len(formal),len(actual),flush=True)
    reused=[]
    for e in g16['entries']:
        if e['label']!='20010':continue
        block=next(b for b in e['blocks'] if b['height']==1)
        assert block['N']==1
        p=ROOT/block['split_payload'];assert sha(p)==block['split_payload_sha256']
        reused.append({'name':f"q6-theta24-20010-copy{e['copy']}",
                       'height':3,'radical_degree':1,'s_order':1,
                       'split_payload':block['split_payload'],
                       'split_payload_sha256':sha(p),
                       'split_h3_support':block['source_terms'],
                       'reason':'s times exact grade16 q4 h1 split source on common A prime'})
    assert len(reused)==2
    receipt={'schema':'p06-grade12-h3-hook-filtered-jets-v1','passed':True,
             'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
             'normalization':'q4 split numerator divided by 2 for A prime; inverse rotor integer scale 2^6=64. q6 carries one explicit s and reuses grade16 q4 first block.',
             'entries':entries+reused,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                             for p in (Q4,Q4_HIGH,Q4_AUDIT,G16,REUSE,OPTIONS,EXE)},
             'scope':'Six first h3 q4/q6 hook jets only. Lower h1 selector, full h3 target and ambient N2 plus sN0 correction remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
